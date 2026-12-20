from pathlib import Path
from decimal import Decimal
import subprocess as sp,zipfile,csv,sys
r=Path(sys.argv[1]).resolve()
base=r/'global'
ext=sys.argv[2] if len(sys.argv)>2 else 'net'
parents={row['case']:Decimal(row['seed_points']) for row in csv.DictReader(open('envelope.csv')) if row['source']=='parents'}
with open(ext+'.csv','w') as f,zipfile.ZipFile(ext+'_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(f);w.writerow(['case','graphs','nodes','links','leaves','updates','first','best_input','candidate','delta','wall'])
 for log in sorted(base.glob('*.'+ext+'log'))+sorted((base/'fresh').glob('*.'+ext+'log')):
   i=log.stem
   lines=log.read_text().split()
   out=log.with_suffix('.'+ext);new=log.parent!=base
   inp=log.with_suffix('.in') if new else r/'I/inputs'/('V'+i+'.in')
   def points(path):
    a=sp.check_output([r/'Astra_research/reproduce/local_scorer',inp,path],text=True)
    return Decimal(a.split('points: ')[1])
   A=points(log.with_suffix('.base') if new else r/'warm'/f'{i}.out');B=points(out)
   name=('new' if new else 'I')+i
   start=max(A,parents.get(name,Decimal(0)))
   w.writerow([name,*lines[1:6],A,start,B,B-start,lines[-1]])
   for p in [out,log]:z.write(p,p.relative_to(base))
