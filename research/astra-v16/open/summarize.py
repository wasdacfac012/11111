from pathlib import Path
import csv
def data(f):return list(csv.DictReader(Path(f+'.csv').open()))
rows=data('controlled')
d={r['case']:float(r['new'])for r in data('inherit')}
with open('first.csv','w')as out:
 w=csv.writer(out);w.writerow(['case','base_first','candidate_first','delta'])
 for r in rows:
  v=float(r['base']);u=d[r['case']]
  w.writerow([r['case'],v,u,round(u-v,10)])
def show(f,vals):
 print(f,len(vals),sum(vals),sum(x>1e-6 for x in vals),sum(x< -1e-6 for x in vals))
for a in ('clock','adaptive','reserve'):
 show(a,[float(r[a+'_delta'])for r in rows if r[a+'_delta']])
for a in ('first','fixed6','flat1','timed'):
 if a=='flat1':show(a,[float(r['score1'])-float(r['score0'])for r in data(a)])
 else:show(a,[float(r['delta'])for r in data(a)])
