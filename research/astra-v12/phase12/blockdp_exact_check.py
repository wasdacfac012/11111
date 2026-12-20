from small_exact import *
from tempfile import TemporaryDirectory
root=BASE/'small_exact';exe=str(BASE/'bin'/'blockdp_exact_check')
rows=[]
with TemporaryDirectory()as td:
  temp=Path(td)
  for k,r in enumerate(csv.DictReader((root/'results.csv').open())):
    p,w=mk(1000081+k);seed=temp/'seed';out=temp/'out';err=temp/'err'
    seed.write_text(' '.join(str(i+1)for i in w)+'\n')
    stats=limited_run([exe,str(seed)],root/'inputs'/f"{r['case']}.in",out,err,4.3,0)
    assert stats['status']=='OK',(k,stats,err.read_text())
    val=validator(root/'inputs'/f"{r['case']}.in",out,str(BASE/'bin'/'scorer'))
    assert val['status']=='OK'and abs(val['score']-float(r['opt_score']))<=5.1e-11,(k,val,r)
    rows.append(dict(case=r['case'],score=val['score'],opt=r['opt_score'],status='EXACT_MATCH'))
save_csv(BASE/'blockdp_exact_check.csv',rows)
print('PASS',len(rows),'singleton-block full subset graphs match 60-digit oracle')
