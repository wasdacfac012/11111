from pathlib import Path
import csv,io,zipfile,subprocess,sys,tempfile
exe=Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as folder, zipfile.ZipFile('fresh_inputs.zip') as inp, zipfile.ZipFile('prefix.zip') as pre,zipfile.ZipFile('cascade_routes.zip') as cand,open('coverage.csv','w') as table:
 d=Path(folder)
 table.write('id,route,n,projections,minimum_jump0,minimum_k0,common0,minimum_jump,minimum_k,common\n')
 for i in range(1,6):
    rows=list(csv.DictReader(io.StringIO(pre.read(f'{i}.prefix').decode())))
    def save(name,k):
       raw=' '.join(str(1+int(r['x'])) for r in rows if int(r['route'])==k and r['model']=='0')
       (d/name).write_text(raw)
    save('target',2);save('cold',0)
    (d/'cascade').write_bytes(cand.read(f'{i}.cascade'))
    for name in ('cold','cascade'):
       result=subprocess.check_output([exe,d/name,d/'target'],input=inp.read(f'{i}.in')).decode()
       table.write(f'{i},{name},'+result);table.flush()
