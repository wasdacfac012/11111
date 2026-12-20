from pathlib import Path
import os,sys,subprocess as sb,csv,math,re
sys.path.insert(0,'phase12')
import benchmark as b
from small_exact import mk,encode
root=Path('phase15/exchange');name=sys.argv[1];e=root/name
if len(sys.argv)<3:
 rows=[];tmp=root/'sample.out'
 for seed in range(1050302,1050428):
  p,w=mk(seed);tmp.write_text(' '.join(str(k+1) for k in w))
  r=sb.run([str(e),str(tmp),'test'],input=encode(p),capture_output=True)
  assert r.returncode==0,(seed,r.stderr)
  x=dict(re.findall(r'(\w+)=([\d.-]+)',r.stderr.decode()))
  assert int(x['tests'])==math.factorial(p.n+1)-1
  rows.append(dict(seed=seed,n=p.n,**x))
 b.save_csv(root/(name+'_small.csv'),rows)
 print('passed',len(rows),sum(int(x['tests']) for x in rows),sum(int(x['legal_nonid']) for x in rows));tmp.unlink();sys.exit()
outdir=root/(name+'_'+sys.argv[2]+'_'+sys.argv[3]);outdir.mkdir(exist_ok=True)
rows=[]
for s in sys.argv[4:] or [f'{i:02}' for i in range(1,26)]:
 c='S03-'+s
 if sys.argv[2]=='dev':
  inst=Path('phase12/dev/inputs')/(s+'.in')
  ref=Path('phase12/dev_baseline/r1')/(s+'.baseline.out');c=s
 else:
  inst=Path('phase15/s03')/(c+'.in');ref=Path('phase15/bench/dev/r1')/(c+'.fused.out')
 assert inst.exists() and ref.exists(),(inst,ref)
 o=outdir/(c+'.out');log=outdir/(c+'.err')
 cmd=[str(e),str(ref),sys.argv[3]]
 m=b.limited_run(cmd,inst,str(o),str(log),4.3,4)
 a=b.validator(inst,ref,'phase12/bin/scorer');assert a['status']=='OK'
 if m['status']=='OK':m.update(b.validator(inst,o,'phase12/bin/scorer'))
 diff=m.get('score',0)-a['score'];print(s,m['status'],round(diff,9),log.read_text()[:100],flush=True)
 rows.append(dict(case=c,baseline=a['score'],delta=diff,**m))
 b.save_csv(outdir/'results.csv',rows)
print('TOTAL',sum(x['delta'] for x in rows))
