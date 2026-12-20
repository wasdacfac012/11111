from decimal import Decimal as D
import csv,sys,json
def load(p):
 t=[json.loads(line,parse_float=D) for line in open(p)]
 return {(r['case'],r['mode']):r for r in t}
a,b=map(load,('first.jsonl','reverse.jsonl'))
w=csv.writer(sys.stdout)
w.writerow(['case','charge','assignment','closure','assignment_gain','closure_gain','total_gain','max_wall','failed','extra_lb2','n'])
s=[D(0)]*6
for i in range(1,6):
 name=f'V{i:03}';runs=[t[name,m]for t in (a,b)for m in range(3)]
 assert len({x['sha256']for x in runs})==1
 x,y,z=[(D(a[name,m]['score'])+D(b[name,m]['score']))/2 for m in range(3)]
 row=[x,y,z,y-x,z-y,z-x];s=[u+v for u,v in zip(s,row)]
 log=dict(x.split('=',1)for x in a[name,2].get('log','').split() if '=' in x)
 w.writerow([name,*row,max(r['wall']for r in runs),sum(r['status']!='OK'for r in runs),log.get('flow',''),log.get('directed','')])
w.writerow(['total',*s])
