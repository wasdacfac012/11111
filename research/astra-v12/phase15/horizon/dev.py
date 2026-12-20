from pathlib import Path
import csv,subprocess as sp,sys,os
p=Path('phase15/horizon')
b=Path('phase15/bench/dev')
recs=list(csv.DictReader((b/'runs.csv').open()))
for j in map(int,sys.argv[2:]):
 r=recs[j-1]; k=r['case']; f=Path('phase15/s03/'+k+'.in')
 inp=f.read_bytes(); rows=inp.decode().splitlines();n=int(rows[0].split()[0]);h=sum(round(float(row.split()[0])*1000) for row in rows[1:n+1])+int(r['gain_milli'])
 for mode in sys.argv[1].split(','):
  a=mode.split('/');prefix=p/(k+'-'+mode.replace('/','_'))
  args=['phase15/bin/horizon',a[0],a[1],str(h),'5.5']+a[2:]
  x=sp.run(args,input=inp,capture_output=True)
  Path(str(prefix)+'.out').write_bytes(x.stdout);Path(str(prefix)+'.err').write_bytes(x.stderr)
  diff='-'
  if not x.returncode:
   y=sp.run(['phase13/bin/scorer',f,str(prefix)+'.out'],capture_output=True,text=True,check=True)
   diff=round(float(y.stdout.split('points: ')[-1].split()[0])-float(r['score']),9)
  print(k,h,mode,x.returncode,x.stderr.decode().strip(),diff,flush=True)
