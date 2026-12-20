"""Audit existing development runs with the unchanged local scorer."""
from pathlib import Path
import subprocess as sp,csv,sys,hashlib
from decimal import Decimal
root=Path(sys.argv[1]).resolve()
scorer=root/'Astra_research/reproduce/local_scorer'
variants=('v15','calendar','pulse','auction','cold')
summary={v:Decimal(0) for v in variants}
wins={v:0 for v in variants}
with open('development.csv','w') as f,open('outputs.sha256','w') as hashes:
 writer=csv.writer(f)
 writer.writerow(['instance','input_sha256',*variants,*['delta_'+v for v in variants[1:]]])
 for i in ('001','006','015','020','025','002','005','014','011','008','009','012','018','021'):
  inp=root/'I/inputs'/f'V{i}.in'
  points=[]
  for j,path in enumerate([root/'warm'/f'{i}.out']+[root/'global'/f'{i}.{ext}' for ext in ('out','pulse','bid','cold')]):
   print(hashlib.sha256(path.read_bytes()).hexdigest(),path.relative_to(root),sep='  ',file=hashes)
   raw=sp.run([scorer,inp,path],text=True,capture_output=True)
   if raw.returncode: print(raw.stdout,file=sys.stderr)
   points.append(Decimal(raw.stdout.split('points: ')[1]) if not raw.returncode else Decimal('0'))
   summary[variants[j]]+=points[-1]
   wins[variants[j]]+=points[-1]>points[0]
  writer.writerow([f'I{i}',hashlib.sha256(inp.read_bytes()).hexdigest(),*points,*[str(v-points[0]) for v in points[1:]]])
for v in variants:print(v,wins[v],summary[v],summary[v]-summary['v15'])
