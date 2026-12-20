from pathlib import Path
import csv,zipfile,subprocess as sp,resource,tempfile,sys,hashlib,time
data=Path('../../../scratch').resolve()
scorer=data/'Astra_research/reproduce/local_scorer'
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
header='case,layer,n,cycles,total,static,best_parent,score_upper,weight_upper,base_weight,min_bill,parent_bill,H,budget'
fields='tried,single,pre,window,feasible,better,best'.split(',')
meta={r['case']:r for r in csv.DictReader((data/'I/manifest.csv').open())}
print(header+','+','.join(k+'_'+f for k in ['coverage','proposal'] for f in fields),flush=True)
with tempfile.TemporaryDirectory() as td,zipfile.ZipFile('../../dual/orbit/orbit.zip')as src,zipfile.ZipFile('portal.zip','w',compression=zipfile.ZIP_DEFLATED)as z:
 for i in range(1,6):
  case='V%03d'%i
  q=data/'I/inputs'/(case+'.in')
  assert hashlib.sha256(q.read_bytes()).hexdigest()==meta[case]['sha256']
  p=Path(td)/(case+'.parents');o=Path(td)/(case+'.out')
  if i!=4:p.write_bytes(src.read('orbit%03d.parents'%i))
  else:
    a=Path('../../tight/cut/direct/004.out').read_text().split()
    for t in range(len(a)-1):
      b=a[:];b[t],b[t+1]=b[t+1],b[t]
      o.write_text(' '.join(b)+'\n')
      v=sp.run([scorer,q,o],capture_output=True,text=True)
      if v.stdout.startswith('valid: yes'):break
    else:raise ValueError('No second route')
    p.write_text(' '.join(a)+'\n'+' '.join(b)+'\n')
  t=time.monotonic()
  run=sp.run([sys.argv[1],p,o],input=q.read_bytes(),capture_output=True,check=True,preexec_fn=limit,timeout=60)
  print(case,'wall',round(time.monotonic()-t,4),file=sys.stderr)
  vals=[]
  for line in run.stdout.decode().splitlines():
    print(case+','+line,flush=True)
    vals+=list(map(float,[line.split(',')[5],line.split(',')[19],line.split(',')[26]]))
  ans=sp.check_output([scorer,q,o],text=True)
  assert ans.startswith('valid: yes') and abs(float(ans.split()[-1])-max(vals))<2e-8
  z.write(p,p.name);z.write(o,o.name);z.writestr(case+'.verdict',ans)
