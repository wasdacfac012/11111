"""Two reversed-order dev rounds. Pin this whole script externally, e.g. taskset -c 0."""
from pathlib import Path
import csv,sys,time,os,signal,subprocess as sp,resource,hashlib
root=Path(os.getenv('ASTRA_WORK','../../scratch')).resolve();root.mkdir(parents=True,exist_ok=True)
inputs=Path(os.getenv('ASTRA_INPUTS',str(root/'I'/'inputs'))).resolve()
scorer=Path(os.getenv('ASTRA_SCORER',str(root/'Astra_research'/'reproduce'/'local_scorer'))).resolve()
out=Path(sys.argv[1] if len(sys.argv)>1 else 'timed');out.mkdir(exist_ok=True)
flat='flat' in str(out)
chain='chain' in str(out)
V=sys.argv[2:] or (['flat0','flat2'] if flat else ['free0','accelerate'])
if not (flat or chain):
 s=Path('emit.cpp').read_text()
 i=s.index('    auto vv=bestSol;')
 j=s.index('   if(m->Dhi',i)
 Path('free0.cpp').write_text(s[:i]+s[j:])
cases=['002','003','012','018','021','058','059'] if flat else ['005','008','009','010','013','017','053','063','073']
if chain:cases=['001','006','015','020','025','054','072']
cases=[c for c in cases if os.getenv('SUBSET') is None or c in os.getenv('SUBSET','').split(',')]
for variant in V:
 if variant==os.getenv('REUSE_BASE'):continue
 sp.run(['g++','-O3','-std=c++17','-march=native',f'{variant}.cpp','-o',root/f'dev{variant}'],check=True)
def pre():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
def run(case,idx,variant):
 p=inputs/('V'+case+'.in')
 tag=out/(case+'_'+str(idx+1)+'_'+variant)
 seed=[15076213,74195027][idx]
 with open(p,'rb') as f,open(tag.with_suffix('.out'),'wb') as a,open(tag.with_suffix('.log'),'wb') as b:
  t=time.monotonic()
  proc=sp.Popen([root/f'dev{variant}','4.03',str(seed)],stdin=f,stdout=a,stderr=b,preexec_fn=pre)
  try:proc.wait(max(0,4.3-(time.monotonic()-t)))
  except sp.TimeoutExpired:proc.kill();proc.wait()
  elapsed=time.monotonic()-t
 if elapsed>4.3:return (0,elapsed,seed,'timeout')
 if proc.returncode:return (0,elapsed,seed,'error'+str(proc.returncode))
 report=sp.run([scorer,p,tag.with_suffix('.out')],text=True,stdout=sp.PIPE,stderr=sp.STDOUT)
 tag.with_suffix('.verdict').write_text(report.stdout)
 if report.returncode or not report.stdout.startswith('valid: yes'):return (0,elapsed,seed,'invalid')
 return (float(report.stdout.split()[-1]),elapsed,seed,'OK')
with open(out/'config.txt','w') as f:
 print('Core set',os.sched_getaffinity(0),'order',V,'cases',cases,file=f)
 for v in V:print(v,hashlib.sha256(Path(v+'.cpp').read_bytes()).hexdigest(),file=f)
w=csv.writer(sys.stdout)
w.writerow(['case','round']+[f'{key}_{v}'for key in ('score','wall','seed','status') for v in V]+['delta'])
for idx in range(2):
 for case in cases:
  r={v:run(case,idx,v) for v in (V if not idx else V[::-1])}
  w.writerow([case,idx+1]+[r[v][k] for k in range(4) for v in V]+[round(r[V[1]][0]-r[V[0]][0],10)])
  sys.stdout.flush()
