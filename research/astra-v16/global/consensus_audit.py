from pathlib import Path
from decimal import Decimal
import subprocess as sp,sys,csv,zipfile
r=Path(sys.argv[1]).resolve()
x=r/'global'
with open('envelope.csv','w') as f,zipfile.ZipFile('envelope_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(f);w.writerow(['case','source','unique','completed','ideal_count','terminal_count','success','seed_points','points','delta','time'])
 for sub in ('parents','extra'):
  for i in ['001','006','015','020','025']:
   prefix=x/f'{i}.{sub}'
   ans=x/f'{i}.{sub}.opt';log=x/f'{i}.{sub}.log'
   a=log.read_text().split()
   verdict=sp.check_output([r/'Astra_research/reproduce/local_scorer',r/'I/inputs'/f'V{i}.in',ans],text=True)
   score=Decimal(verdict.split('points: ')[1])
   assert abs(score-Decimal(a[7]))<Decimal('0.000000001')
   baseline=Decimal(a[6]).quantize(Decimal('0.0000000001'))
   w.writerow([f'I{i}',sub,*a[1:6],baseline,score,score-baseline,a[9]])
   for route in (prefix,ans,log):z.write(route,route.name)
 for route in [*x.glob('*.pre'),*x.glob('*.post')]:
  z.write(route,route.name)
