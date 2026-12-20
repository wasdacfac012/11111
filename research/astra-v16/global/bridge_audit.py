from pathlib import Path
from decimal import Decimal
import csv,sys,zipfile,subprocess as sp
r=Path(sys.argv[1]).resolve()
base=r/'global'
with open('bridge.csv','w') as f,open('scarcity.csv','w') as a,zipfile.ZipFile('bridge_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
   wc=csv.writer(f);wt=csv.writer(a)
   wc.writerow(['case','mode','pool','candidates','rowcol','assignment','unique','tried','work','updates','best_parent','score','delta','wall','capped','ends'])
   wt.writerow(['case','base','reverse','delta','common_edges','intersection_score'])
   for i in ['001','006','015','020','025']:
     def score(path):
       verdict=sp.check_output([r/'Astra_research/reproduce/local_scorer',r/'I/inputs'/f'V{i}.in',path],text=True)
       return Decimal(verdict.split('points: ')[1])
     def edges(path):
       p=path.read_text().split();return set(zip(p,p[1:]))
     one=r/'warm'/f'{i}.out';two=base/f'{i}.price'
     A,B=score(one),score(two)
     wt.writerow([i,A,B,B-A,round(len(edges(one)&edges(two))/len(edges(one)),6),score(base/f'{i}.merge')])
     for ext in ('match','long'):
       path=base/f'{i}.{ext}'
       lines=(base/f'{i}.{ext}log').read_text().splitlines()
       s=lines[0].split()
       best=Decimal(s[9]).quantize(Decimal('0.0000000001'))
       c=score(path)
       extra=[k.split('=')[1] for k in lines[1].split()] if len(lines)>1 else ['','']
       wc.writerow([i,ext,*s[1:9],best,c,c-best,s[11],*extra])
     for ext in ('price','pricelog','merge','combined','match','matchlog','long','longlog'):
       p=base/f'{i}.{ext}';z.write(p,p.name)
