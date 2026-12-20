from pathlib import Path
from decimal import Decimal
import subprocess,tempfile,zipfile,sys,time,resource
exe=Path(sys.argv[1]).resolve()
def limits():resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
with tempfile.TemporaryDirectory() as folder,zipfile.ZipFile('parents.zip') as z:
 print('case,anchor,score,delta,rounds,finished,updates,budget_rejected,max_changes,final_changes,best_changed,transitions,improved_keys,internal,wall,status',flush=True)
 for path in z.namelist():
   if not path.endswith('.in'):continue
   code=path.split('.')[0];inp=z.read(path);raw=z.read(path[:-2]+'pool').splitlines()[0]
   ref=Path(folder)/'anchor';ref.write_bytes(raw)
   out=Path(code+'.k1')
   start=time.monotonic()
   try:result=subprocess.run([exe,ref,sys.argv[2] if len(sys.argv)>2 else '1.65',out],input=inp,capture_output=True,timeout=.30 if len(sys.argv)>2 else 2.0,preexec_fn=limits)
   except subprocess.TimeoutExpired:
      print(code+',,0,'+','*12+'timeout',flush=True);continue
   wall=time.monotonic()-start
   if result.returncode!=0 or wall>(.30 if len(sys.argv)>2 else 2.0):
      print(code+',,0,'+','*12+str(result.returncode),flush=True);print(result.stderr,file=sys.stderr);continue
   print(code+','+result.stdout.decode().strip()+f',{wall:.6f},OK',flush=True)
