"""Two rounds on the mature-only path. These are I development cases."""
from pathlib import Path
import csv,re,resource,os,sys,time,subprocess as sp,zipfile
from decimal import Decimal as R
source=Path(__file__).resolve().parent
d,scorer,work=map(Path,sys.argv[1:4])
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
cases=['033','036','039','047','050','028']
store=work/'runs';store.mkdir(exist_ok=True)
with (source/'paired.csv').open('w')as h,zipfile.ZipFile(source/'paired.zip','w',compression=8)as z:
 w=csv.writer(h);w.writerow('run case exe valid score elapsed profile profile_time'.split())
 for run in (1,2):
  for case in cases:
   inp=d/'inputs'/('V'+case+'.in')
   for name in (['base','test']if run==1 else ['test','base']):
    out=store/f'r{run}_{case}_{name}.out';log=out.with_suffix('.log')
    start=time.monotonic()
    with inp.open()as f,out.open('w')as g,log.open('w')as e:
       try:
          t=sp.run([work/name],stdin=f,stdout=g,stderr=e,timeout=4.30,preexec_fn=limits)
          status='ok'if t.returncode==0 else f'exit{t.returncode}'
       except sp.TimeoutExpired:status='timeout'
    elapsed=time.monotonic()-start
    score=R(0);profile='';dt=''
    if status=='ok':
       info=sp.run([scorer,inp,out],text=True,capture_output=True)
       if 'valid: yes'in info.stdout:
           score=R(re.search(r'points: ([0-9.]+)',info.stdout)[1])
       else:status='invalid'
    match=re.search(r'gap_profile ([01]) ([.e+0-9-]+)',log.read_text())
    if match:profile,dt=match.groups()
    z.write(out,out.name);z.write(log,log.name)
    w.writerow([run,case,name,status,score,elapsed,profile,dt]);h.flush()
