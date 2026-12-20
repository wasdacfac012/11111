"""Put paired development scores in a single table without interpreting them as blind."""
import csv,sys
from pathlib import Path
from decimal import Decimal as D
def table(name):
 return list(csv.DictReader(open(name+'.csv',newline='')))
def record(phase,method,case,round,a,b,sa,sb,file):
 assert (sa=='OK' or D(a)==0) and (sb=='OK' or D(b)==0)
 w.writerow([phase,method,case,round,a,b,D(b)-D(a),sa,sb,file+'.csv'])
w=csv.writer(sys.stdout)
w.writerow('phase method case round baseline candidate delta status0 status source'.split())
for phase,items in [('chain1',[('chain1',[1]),('chain23',[2,3]),('coherence',[9]),('hell',[10]),('clash',[11]),('junction',[12]),('pack',[13]),('recency',[14]),('coincide',[15]),('exclusive',[16]),('source',[17])]),
                    ('flat1',[('flat1',[1]),('calendar',[2,3,5])]),
                    ('second',[('second',[4]),('reply',[5]),('quad',[6]),('replay',[7]),('lag',[8])])]:
  base={row['case']:row for row in table(phase)}
  for name,methods in items:
    for method in methods:
      for r in table(name):
        case=r['case'];q=base[case]
        record(phase,('flat'if phase.startswith('flat') else 'chain')+str(method),case,'',q['score0'],r['score'+str(method)],q['status0'],r['status'+str(method)],name)
for name,method in [('fixed6','inherit'),('fixed6.history','inherit'),('fresh','chain4'),('fresh6','chain6'),('fresh10','chain10')]:
  for r in table(name):
    code=method[5:] if method.startswith('chain') else '1'
    record(name,method,r['case'],'',r['base'],r['candidate'],r.get('status0','OK'),r['status'+code],name)
for f in sorted(Path('.').glob('timed*.csv')):
 for r in table(f.stem):
    a,b=[k[6:]for k in r if k.startswith('score_')]
    record('timed-dev',b,r['case'],r['round'],r['score_'+a],r['score_'+b],r['status_'+a],r['status_'+b],f.stem)
