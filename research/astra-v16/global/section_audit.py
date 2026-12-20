from pathlib import Path
from decimal import Decimal
import subprocess as sp,zipfile,csv,sys
r=Path(sys.argv[1]).resolve()
base=r/'global'
ext=sys.argv[2] if len(sys.argv)>2 else 'sect'
prefix='section' if ext=='sect' else ext
with open(prefix+'.csv','w') as f,zipfile.ZipFile(prefix+'_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(f);w.writerow(['case','rounds','solved','matrices','states','updates','base','candidate','delta','wall'] if ext in ('port','mix','flex','jump') else ['case','rounds','nodes','agree','dual_solves','updates','base','candidate','delta','wall'] if ext=='fork' else ['case','rounds','solved','witnesses','states','updates','base','candidate','delta','wall'] if ext in ('ax','tape','port','mix') else ['case','rounds','positive_ub','exhausted','visited','updates','base','candidate','delta','wall'])
 for log in sorted(base.glob('*.'+ext+'log'))+sorted((base/'fresh').glob('*.'+ext+'log')):
   i=log.stem
   lines=log.read_text().split()
   out=log.with_suffix('.'+ext);new=log.parent!=base
   inp=log.with_suffix('.in') if new else r/'I/inputs'/('V'+i+'.in')
   def points(path):
    a=sp.check_output([r/'Astra_research/reproduce/local_scorer',inp,path],text=True)
    return Decimal(a.split('points: ')[1])
   A=points(log.with_suffix('.base') if new else r/'warm'/f'{i}.out');B=points(out)
   if ext in ('mix','jump') and not new:
    for row in csv.DictReader(open('envelope.csv')):
     if row['case']=='I'+i and row['source']=='parents':A=max(A,Decimal(row['seed_points']))
   w.writerow([('new' if new else 'I')+i,*lines[1:6],A,B,B-A,lines[-1]])
   for p in [out,log]:z.write(p,p.relative_to(base))
