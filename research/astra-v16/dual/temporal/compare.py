import csv,sys,re,hashlib,zipfile
from pathlib import Path
from decimal import Decimal as D
data=Path('../../../scratch')
meta={r['case']:r for r in csv.DictReader((data/'I/manifest.csv').open())}
groups=[('../tree/base.csv','open',1,'openTime'),('../tree/flat2.csv','flat',1,'flatTime'),('../tree/base.csv','open',1,'coupled1'),('../../open/fixed6.csv','open',6,'coupled6')]
with open('comparison.csv','w') as f,zipfile.ZipFile('routes.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
  table=csv.writer(f)
  table.writerow('type,rounds,variant,case,n,m,sha256,base,score,delta,cpu,wall,status,changes,states'.split(','))
  for src,group,count,name in groups:
    path=Path(name+'.csv')
    if not path.exists():continue
    a={r['case']:D(r['candidate' if count==6 else 'score']) for r in csv.DictReader(open(src))}
    rs=list(csv.DictReader(path.open()))
    if len(rs)!=len(a):continue
    win,loss,total,delta,cpu,changes,states=0,0,D(0),D(0),D(0),0,0
    for r in rs:
      k=r['case'];case='V'+k;head=meta[case]
      assert hashlib.sha256((data/'I/inputs'/(case+'.in')).read_bytes()).hexdigest()==head['sha256']
      b=a[k];s=D(r['score'])
      for ext in ['.log','.out']:
        ff=data/(name+k+ext)
        z.write(ff,ff.name)
      ll=(data/(name+k+'.log')).read_text()
      events=re.findall('temporal changes=([0-9]+) states=([0-9]+)',ll)
      assert len(events)==count,(name,case,ll)
      x,y=map(int,events[-1])
      table.writerow([group,count,name,case,head['n'],head['m'],head['sha256'],b,s,s-b,r['cpu'],r['wall'],r['status'],x,y])
      win+=s>b;loss+=s<b;total+=s;delta+=s-b;cpu+=D(r['cpu']);changes+=x;states+=y
    print(name,'vs',total-delta,'score',total,'delta',delta,'W/T/L',win,len(rs)-win-loss,loss,'cpu',cpu,'changes',changes,'states',states)
