from pathlib import Path
import csv,hashlib,io,sys,tempfile,subprocess
sys.path.insert(0, str(Path(sys.argv[1]).absolute()))
import Astra_V11_samples as data
dest=Path(sys.argv[2])
scorer=Path(sys.argv[3]).absolute()
key=hashlib.sha256(b"Astra independent transfer test / V16 / first full 75 / no outcome filtering").digest()
print('key',key.hex(),flush=True)
dest.mkdir(parents=True,exist_ok=False)
rows=[];manifest=[]
for name,slot,n,d in data.schedule(key):
 b,w,r=data.instance(key,name,slot,n,d)
 fp=dest/('U'+d['group'][1:])/(name+'.in')
 fp.parent.mkdir(exist_ok=True)
 fp.write_bytes(b)
 with tempfile.NamedTemporaryFile() as witness:
  witness.write(w);witness.flush()
  s=subprocess.check_output([scorer,fp,witness.name],text=True)
  assert f"cost: {r['witness_cost']} / {r['budget']}" in s
 manifest.append(r['sha256']+'  '+str(fp.relative_to(dest))+'\n')
 rows.append(r)
assert len(set(x['n'] for x in rows))==75
with (dest/'manifest.csv').open('w') as f:
 writer=csv.DictWriter(f,rows[0]);writer.writeheader();writer.writerows(rows)
(dest/'inputs.sha256').write_text(''.join(manifest))
print('verified',len(rows),'witnesses discarded',hashlib.sha256((dest/'inputs.sha256').read_bytes()).hexdigest())
