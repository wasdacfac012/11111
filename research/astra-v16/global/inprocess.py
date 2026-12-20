"""Development diagnostic only. Store pre/post permutations in one run."""
from pathlib import Path
import argparse,subprocess as sp,csv,time,resource,os,hashlib
from decimal import Decimal
a=argparse.ArgumentParser()
a.add_argument('root',type=Path)
a.add_argument('--cpu',type=int,default=2)
t=a.parse_args()
r=t.root.resolve()
base=r/'Astra_research/comparison_sources/V15a_survival.cpp'
data=r/'I/inputs'
save=r/'global'
file=save/'trace.cpp'
cmd=['python3','build_chain.py',base,file,'--part3']
sp.run(cmd,check=True)
src=file.read_text().replace('   try{consensus::finishEnvelope(end-.003);}', '''   cerr<<setprecision(12)<<sec()<<" "<<envelopeParents.size()<<"\\n";
   for(int x:ans)cerr<<x+1<<" ";
   cerr<<"\\n";
   try{consensus::finishEnvelope(end-.003);}''').replace('   if(o.trace)fprintf(stderr,"record','   cerr<<sec()<<"\\n";\n   if(o.trace)fprintf(stderr,"record')
file.write_text(src)
exe=save/'trace'
sp.run(['g++','-std=c++17','-O3','-march=native',file,'-o',exe],check=True)
def cap():
 os.sched_setaffinity(0,{t.cpu});resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
def score(inp,out):
 s=sp.check_output([r/'Astra_research/reproduce/local_scorer',inp,out],text=True)
 return Decimal(s.split('points: ')[1])
with open('trace.csv','w') as f:
 writer=csv.writer(f)
 writer.writerow(['case','seed','code','wall','pre_wall','post_wall','captured','pre','post','delta','pre_sha','post_sha'])
 for seed in (15076213,21845899):
  for i in ['001','006','015','020','025']:
   inp=data/f'V{i}.in'
   pre=save/f'{i}.{seed}.pre';post=save/f'{i}.{seed}.post'
   before=after=Decimal(0);w0=w1=n='';f0=f1=''
   code='timeout'
   start=time.monotonic()
   try:
    with inp.open('rb') as src:
     out=sp.run([exe,'auto','3.94',str(seed)],stdin=src,preexec_fn=cap,timeout=4.3,capture_output=True,text=True)
     elapsed=time.monotonic()-start
    code=out.returncode
    if code==0 and elapsed<=4.30:
      line=out.stderr.splitlines()
      w0,n=line[0].split();w1=line[2]
      pre.write_text(line[1]+'\n');post.write_text(out.stdout)
      before=score(inp,pre);after=score(inp,post)
      f0,f1=(hashlib.sha256(z.read_bytes()).hexdigest() for z in (pre,post))
   except sp.TimeoutExpired:
    elapsed=time.monotonic()-start
   except Exception as e:code=str(e)
   writer.writerow([i,seed,code,round(elapsed,6),w0,w1,n,before,after,after-before,f0,f1]);f.flush()
   print(i,seed,code,w0,w1,n,before,after,after-before,flush=True)
