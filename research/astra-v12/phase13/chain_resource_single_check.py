#!/usr/bin/env python3
"""Post-freeze, post-blind packaging check; no new inputs or parameter selection."""
from pathlib import Path
import sys,subprocess,csv,json
from decimal import Decimal,localcontext
P13=Path(__file__).resolve().parent
P12=P13.parent/'phase12';sys.path.insert(0,str(P12))
from benchmark import read_problem,parse_output,score_order,validator
src=P12/'small_exact'
truth={x['case']:Decimal(x['opt_score']) for x in csv.DictReader((src/'results.csv').open())}
special=[P12/'chain_exact_bench'/'inputs'/'C10_500_3_tight.in',P13/'chain_resource_dev'/'inputs'/'R11_500_12_flat0.in']
dev_truth={x['case']:Decimal(x['decimal_score']) for x in csv.DictReader((P13/'chain_resource_dev'/'runs.csv').open()) if x['mode']=='full' and x['cert_proof']=='GLOBAL_OPTIMUM'}
truth.update({x.stem:dev_truth[x.stem] for x in special})
rows=[]; outroot=P13/'chain_resource_single_check';outroot.mkdir(exist_ok=True)
for f in list(sorted((src/'inputs').glob('*.in')))+special:
 p=read_problem(str(f));values=[]
 for mode in ('chain_resource','chain_resource_single'):
  z=subprocess.run([str(P13/'bin'/mode),'3.65','affine','full'],input=f.read_bytes(),capture_output=True,check=True,timeout=4.3)
  out=outroot/f'{f.stem}.{mode}.out';err=out.with_suffix('.err')
  out.write_bytes(z.stdout);err.write_bytes(z.stderr)
  d=json.loads(z.stderr);assert d['proof']=='GLOBAL_OPTIMUM',(f,mode,d['proof'])
  ev=validator(f,out,str(P12/'bin'/'scorer'));assert ev['status']=='OK',(f,mode,ev)
  val=score_order(p,parse_output(out),True)['score']
  with localcontext() as ctx:
   ctx.prec=70
   lo=Decimal(d['raw_lo'])*100/Decimal(d['raw_scale'])/d['normalizer']
   hi=Decimal(d['raw_upper'])*100/Decimal(d['raw_scale'])/d['normalizer']
   assert val==truth[f.stem] and lo<=val<=hi,(f,mode,lo,val,hi,truth[f.stem])
  values.append((z.stdout,{k:v for k,v in d.items() if k not in ('time','rss_kib')}))
 rows.append({'case':f.stem,'score':str(val),'same_order':values[0][0]==values[1][0],'same_certificate_non_time':values[0][1]==values[1][1],'proof':d['proof']})
 assert values[0]==values[1],f
with (outroot/'results.csv').open('w')as fp:
 w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('PASS',len(rows),'cases',2*len(rows),'legal exact outputs and matching order + certificate excluding time/RSS')
for r in rows[-2:]:print(r)
