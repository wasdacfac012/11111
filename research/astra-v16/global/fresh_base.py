from pathlib import Path
import csv,subprocess as sp,sys,resource,time
from decimal import Decimal
r=Path(sys.argv[1]).resolve()
def cap():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
with open('fresh_base.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','family','sha256','baseline','candidate','delta','code','wall'])
 for row in csv.DictReader(open('fresh.csv')):
  case=row['case'];src=r/'global/fresh'/f'{case}.in';out=src.with_suffix('.base')
  code='timeout';pts='0';start=time.monotonic()
  try:
   with src.open('rb') as fi:
    a=sp.run([r/'v15','3.9','15076213'],stdin=fi,capture_output=True,timeout=4.3,preexec_fn=cap)
    elapsed=time.monotonic()-start
   out.write_bytes(a.stdout);out.with_suffix('.base.log').write_bytes(a.stderr)
   code=a.returncode
   if code==0 and elapsed<=4.30:
    scorer=sp.run([r/'Astra_research/reproduce/local_scorer',src,out],capture_output=True,text=True)
    if scorer.returncode:code='invalid'
    else:pts=scorer.stdout.split('points: ')[-1].strip()
  except sp.TimeoutExpired:elapsed=time.monotonic()-start
  w.writerow([case,row['family'],row['sha256'],pts,row['score'],Decimal(row['score'])-Decimal(pts),code,round(elapsed,6)]);f.flush()
