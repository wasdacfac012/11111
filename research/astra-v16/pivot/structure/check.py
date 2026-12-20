import csv,io,subprocess,sys,tempfile,zipfile
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'global'
exe=Path(sys.argv[1]).resolve()
with zipfile.ZipFile(root/'fresh_inputs.zip') as inp,zipfile.ZipFile(root/'prefix.zip') as pre,zipfile.ZipFile(root/'cascade_routes.zip') as casc,zipfile.ZipFile(root/'protect.zip') as prot,zipfile.ZipFile(root/'activation_routes.zip') as act,tempfile.TemporaryDirectory() as folder:
 d=Path(folder)
 print('id,origin,n,to_reference,necessary,penalty,optimum,threshold_num,denominator',flush=True)
 for i in range(1,6):
    rows=list(csv.DictReader(io.StringIO(pre.read(f'{i}.prefix').decode())))
    def save(name,k):
       text=' '.join(str(1+int(r['x'])) for r in rows if int(r['route'])==k and r['model']=='0')
       (d/name).write_text(text)
    save('target',2);save('cold',0);save('joined',1)
    (d/'cascade').write_bytes(casc.read(f'{i}.cascade'))
    (d/'protect').write_bytes(prot.read(f'{i}.protect'))
    (d/'frontier').write_bytes(act.read(f'fresh/{i}.out'))
    names=['cold','joined','cascade','protect','frontier']
    result=subprocess.check_output([exe,d/'target',*(d/s for s in names)],input=inp.read(f'{i}.in')).decode().splitlines()
    names+=['union'+str(k) for k in range(2,len(names)+1)]
    assert len(result)==len(names)
    for name,text in zip(names,result):
       n,r,k,a,f,t,b=map(int,text.split(','))
       if k:assert b*(f-a*(k-1))>t>=b*(f-a*k)
       print(f'{i},{name},'+text,flush=True)
