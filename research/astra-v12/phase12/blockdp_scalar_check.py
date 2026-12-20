from small_exact import *
from tempfile import TemporaryDirectory
root=BASE/'small_exact';exe=str(BASE/'bin'/'blockdp_scalar_check')
count=0;cntseq=0;rows=[]
with TemporaryDirectory() as td:
  temp=Path(td)
  for k,r in enumerate(csv.DictReader((root/'results.csv').open())):
    p,w=mk(1000081+k);p.budget=10**15
    path=root/'inputs'/f"{r['case']}.in";seed=temp/'seed'
    seed.write_text(' '.join(str(i+1)for i in w)+'\n')
    full=k%2
    selected={i for t,i in enumerate(w) if full or t%2==0 or t==p.n-1}
    bb=[i for i in w if i not in selected]
    q=sum(p.quality)+score_order(p,w)['gain_milli'];q=max(1,q)
    mx=-1e99;valid=0
    for order in permutations(range(p.n)):
      if [i for i in order if i not in selected]!=bb:continue
      try:v=score_order(p,order)
      except ValueError:continue
      linear=v['gain_milli']/q-v['risk_milli']/500000-v['cost']/p.budget
      mx=max(mx,linear);valid+=1
    proc=subprocess.run([exe,str(seed),str(full)],input=path.read_bytes(),capture_output=True)
    assert proc.returncode==0,(k,proc.stderr)
    q0,a,b,fa,fb=proc.stdout.split();assert int(q0)==q
    a,b=float(a),float(b)
    assert abs(a-mx)<2e-13 and abs(b-mx)<2e-13,(k,a,b,mx)
    cntseq+=valid;count+=1
    rows.append(dict(case=r['case'],full=full,selected=len(selected),feasible=valid,enumeration=mx,dense=a,sparse=b))
save_csv(BASE/'blockdp_scalar_check.csv',rows)
print('PASS',count,cntseq,'valid permutations; dense and sparse scalar graphs match full enumeration without active budget')
