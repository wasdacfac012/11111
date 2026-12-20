from pathlib import Path
from decimal import Decimal as D
import csv,json,subprocess as sp,sys,hashlib
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
rows=[]
for r in csv.DictReader((HERE/'s03_915_cases.csv').open()):
 key=r['case']
 orig=ROOT/'phase15/s03'/(key+'.in')
 warm=ROOT/'upload15/Primal/formal_historical_S03_macro'/('R1_'+key+'_control.out')
 assert hashlib.sha256(orig.read_bytes()).hexdigest()==r['input_sha256']
 run=sp.run([str(HERE/'diagnose'),str(warm)],stdin=orig.open('rb'),capture_output=True,check=True)
 x=json.loads(run.stdout,parse_float=D)
 row=dict(case=key,branch=r['branch'],upper=D(r['upper']),v11=D(r['v11']),**x)
 print(key,r['branch'],x['n'],x['width'],x['max_active'],x['max_chain'],x['ap_upper'],row['upper'],x['witness'],round(x['log_arc'],5),round(x['log_bill'],5),x['ap_common'],x['ap_cycles'])
 rows.append(row)
with (HERE/'structure.csv').open('w')as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
