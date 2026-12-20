from pathlib import Path
import subprocess as sp,zipfile,tempfile,sys,resource
print('case,n,k,hull_cpu_seconds,neutral_cpu_seconds,discrete_cpu_seconds,advance_ns,strict_positions,mean_bound_change,checksum')
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile('../../../dual/orbit/orbit.zip')as a:
 for i in '001 006 015 020 025 054 072'.split():
  p=Path(tmp)/'donor';p.write_bytes(a.read('orbit'+i+'.parents').splitlines()[0])
  with open('../../../../scratch/I/inputs/V'+i+'.in','rb')as f:
   out=sp.check_output([sys.argv[1],p],stdin=f,preexec_fn=limit)
  print('V'+i+','+out.decode().strip(),flush=True)
