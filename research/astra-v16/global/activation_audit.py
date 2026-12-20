from pathlib import Path
from decimal import Decimal
import subprocess as sp,zipfile,csv,sys
r=Path(sys.argv[1]).resolve()
base=r/'global'
with open('activation.csv','w') as f,zipfile.ZipFile('activation_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(f);w.writerow(['case','choices','attempted','started','labels','updates','base','activation','delta','wall'])
 for log in sorted(base.glob('*.actlog')):
   i=log.stem
   lines=log.read_text().split()
   out=base/(i+'.act');inp=r/'I/inputs'/('V'+i+'.in')
   def points(path):
    a=sp.check_output([r/'Astra_research/reproduce/local_scorer',inp,path],text=True)
    return Decimal(a.split('points: ')[1])
   A=points(r/'warm'/f'{i}.out');B=points(out)
   w.writerow([i,*lines[1:6],A,B,B-A,lines[-1]])
   for p in [out,log]:z.write(p,p.name)
 for p in sorted((base/'fresh').glob('*')):
   if p.suffix!='.in':z.write(p,p.relative_to(base))
