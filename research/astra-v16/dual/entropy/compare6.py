import csv,sys,hashlib,zipfile
from decimal import Decimal as D
from pathlib import Path
data=Path('../../../scratch')
meta={r['case']:r for r in csv.DictReader((data/'I/manifest.csv').open())}
base={r['case']:D(r['candidate']) for r in csv.DictReader(open('../../open/fixed6.csv'))}
common={r['case']:D(r['score']) for r in csv.DictReader(open('../tree/csix.csv'))}
rows=list(csv.DictReader(open('spec6.csv')))
assert len(rows)==len(base)
w=csv.writer(sys.stdout)
w.writerow('case,type,n,m,sha256,base,common,spectral,delta_base,delta_common,cpu,wall,status'.split(','))
win,loss,total,cpu=0,0,D(0),D(0)
with zipfile.ZipFile('routes6.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
  for r in rows:
    k=r['case'];case='V'+k;head=meta[case]
    assert hashlib.sha256((data/'I/inputs'/(case+'.in')).read_bytes()).hexdigest()==head['sha256']
    b=base[k];t=common[k];s=D(r['score'])
    for ext in ['.log','.out']:
      ff=data/('spec6'+k+ext)
      z.write(ff,ff.name)
    w.writerow([case,head['type'],head['n'],head['m'],head['sha256'],b,t,s,s-b,s-t,r['cpu'],r['wall'],r['status']])
    win+=s>b;loss+=s<b;total+=s;cpu+=D(r['cpu'])
print('score',total,'base',total-sum(base.values()),'common',total-sum(common.values()),'W/T/L',win,len(rows)-win-loss,loss,'cpu',cpu,file=sys.stderr)
