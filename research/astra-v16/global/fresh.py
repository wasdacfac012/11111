from pathlib import Path
import sys, subprocess as sp,csv,hashlib,os,time,resource
root=Path(sys.argv[1]).resolve()
src=root/'Astra_research/reproduce'
dest=root/'global/fresh'
dest.mkdir(exist_ok=True)
os.chdir(src)
sys.path.insert(0,str(src))
import generate
seed=547349311
def cap():
 resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
with (Path(__file__).resolve().parent/'fresh.csv').open('w') as out:
 w=csv.writer(out);w.writerow(['case','family','n','input_seed','sha256','initial','score','delta','code','wall','rounds','labels','improvements'])
 for row in list(csv.DictReader(open('profiles.csv')))[:5]:
  i=row['point'];instance=dest/(i+'.in')
  generate.build(row,seed,instance)
  initial=score=cycles=labels=wins=0;code='timeout';start=time.monotonic()
  try:
   with instance.open('rb') as f:
    a=sp.run([root/'global/frontier','3.9','15076213'],stdin=f,capture_output=True,timeout=4.3,preexec_fn=cap)
    elapsed=time.monotonic()-start;code=a.returncode
   (dest/(i+'.log')).write_bytes(a.stderr)
   if code==0 and elapsed<=4.3:
    answer=dest/(i+'.out');answer.write_bytes(a.stdout)
    initial,pts,cycles,labels,wins,wall=a.stderr.decode().split()
    res=sp.run([src/'local_scorer',instance,answer],text=True,capture_output=True)
    if res.returncode:code='invalid'
    else:score=float(res.stdout.split('points: ')[-1])
  except sp.TimeoutExpired:elapsed=time.monotonic()-start
  w.writerow([i,row['family'],row['n'],seed,hashlib.sha256(instance.read_bytes()).hexdigest(),initial,score,round(score-float(initial),10),code,round(elapsed,6),cycles,labels,wins]);out.flush()
