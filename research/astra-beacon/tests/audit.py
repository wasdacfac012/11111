import csv,sys,json,decimal,re,hashlib,math
from collections import defaultdict,Counter
from pathlib import Path
reid=re.compile(rb'^[0-9]{1,10}$')
def fixed(x):
 a,b,c=x.partition(b'.');return int(a or b'0')*1000+int((c+b'000')[:3])
def audit(inp,out):
 s=inp.read_bytes().split();n,L,B=map(int,s[:3]);q=[];o=[];p=[];d=[]
 for i in range(3,3+4*n,4):
    q.append(fixed(s[i]));o.append(int(s[i+1]));p.append(int(s[i+2]));d.append(int(s[i+3]))
 r=out.read_bytes().split();assert all(reid.fullmatch(x)for x in r)
 seq=[int(x)-1 for x in r];assert sorted(seq)==list(range(n))
 pos=[0]*n
 for j,i in enumerate(seq):pos[i]=j
 k0=3+4*n;k1=k0+n*n;k2=k1+n*n;m=int(s[k2]);e=k2+1+2*m
 for i in range(0,2*m,2):assert pos[int(s[k2+1+i])-1]<pos[int(s[k2+2+i])-1]
 for i,t in enumerate(pos):assert int(s[e+2*i])-1<=t<=int(s[e+2*i+1])-1
 C=0;ctx=L;G=R=0
 for j,i in enumerate(seq):
    C+=ctx*p[i]+o[i]*d[i];ctx+=o[i]
    if j+1<n:
       b=i*n+seq[j+1];G+=fixed(s[k0+b]);R+=fixed(s[k1+b])
 assert C<=B
 with decimal.localcontext()as c:
    c.prec=45
    D=decimal.Decimal
    X=sum(q)+G;norm=sum(q)+100000*(n-1)
    score=100*(D(X)/norm if norm else D(1))*(-D(C)/B-D(R)/500000).exp()
 return dict(n=n,edges=m,exact_score=str(score),cost=C,budget=B,output_sha256=hashlib.sha256(out.read_bytes()).hexdigest())
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
rows=[];sums=[];compar=[];comparstats=[]
for name in ['ordinary','narrow','beacon_ordinary','beacon_narrow']:
 run=root/('test_'+name)/'runs.csv'
 if not run.exists():continue
 data=list(csv.DictReader(run.open()));ff=root/name/'inputs'
 manifest={x['case']:x for x in csv.DictReader((ff.parent/'manifest.csv').open())}
 sent={k:h for h,k in map(str.split,(run.parent/'input_sha256.txt').read_text().splitlines())}
 assert set(sent)=={case+'.in' for case in manifest}
 for k,pv in sent.items():assert hashlib.sha256((ff/k).read_bytes()).hexdigest()==pv==manifest[k[:-3]]['sha256']
 slots=defaultdict(dict)
 for x in data:
    y=x.copy();k=x['case'];m=manifest[k];p=ff/(k+'.in')
    y['suite']=name;y['size']=int(m['n']);y['shape']=m['type'];y['input_sha256']=sent[p.name]
    y['window_volume']=round(int(m['window_volume'])/int(m['n'])**2,9)
    ro=run.parent/f"R{x['round']}_{k}_{x['arm']}.out"
    if x['status']=='OK':
      values=audit(p,ro); assert values['output_sha256']==x['stdout_sha256']
      assert abs(float(values['exact_score'])-float(x['score']))<5.1e-11,(name,x,values)
      y.update(values)
    else:assert float(x['score'])==0
    try:t=json.loads(x['log'])
    except (ValueError,TypeError):t={}
    for q,v in t.items():y['solver_'+q]=v
    rows.append(y);slots[(x['case'],x['round'])][x['arm']]=y
 assert len(slots)==2*len(manifest) and all(len(v)==3 for v in slots.values())
 arms=sorted({x['arm']for x in data})
 counts={k:0 for k in arms}
 for k in manifest:
    options=[row for (c,r),b in slots.items() if c==k for row in b.values()]
    top=max(float(x['score'])for x in options)
    for y in options:
       if y.get('solver_global_exact') is True:
          assert y['status']=='OK' and float(y['score'])+5.1e-10>=top,(name,k,y,top)
          counts[y['arm']]+=1
 for arm in arms:
   R=[x for s in slots.values() for x in s.values() if x['arm']==arm]
   rnd=lambda k:sum(float(x['score'])for x in R if x['round']==k)
   I=dict(suite=name,arm=arm,cases=len(manifest),runs=len(R),r1=rnd('1'),r2=rnd('2'),avg=(rnd('1')+rnd('2'))/2,
          count_valid=sum(x['status']=='OK'for x in R),max_wall=max(float(x['wall'])for x in R),max_rss=max(int(x['rss_kib'])for x in R),proof_labels=counts[arm])
   sums.append(I)
 for a,b in (('f15','m04'),('tide','f15'),('beacon','f15'),('beacon','sterile')):
    if a not in arms or b not in arms:continue
    d=defaultdict(list)
    for (k,r),v in sorted(slots.items()):
        A,B=v[a],v[b]
        dt=float(A['score'])-float(B['score']);d[k].append(dt)
        compar.append(dict(suite=name,case=k,round=r,variant=a,control=b,variant_score=A['score'],control_score=B['score'],delta=dt,shape=A['shape']))
    av=[sum(d[k])/2 for k in d];summ=dict(suite=name,variant=a,control=b,diff=sum(av),r1=sum(a[0]for a in d.values()),r2=sum(a[1]for a in d.values()),
              wins=sum(x>1e-8 for x in av),ties=sum(abs(x)<=1e-8 for x in av),losses=sum(x< -1e-8 for x in av))
    comparstats.append(summ)
 for x in sums:
    if x['suite']==name:print(x)
 for x in comparstats:
    if x['suite']==name:print(x)
for nm,z in [('audited_runs',rows),('totals',sums),('paired',compar),('paired_totals',comparstats)]:
 if z:
    with (out/(nm+'.csv')).open('w',newline='')as f:
       w=csv.DictWriter(f,list(dict.fromkeys(k for r in z for k in r)));w.writeheader();w.writerows(z)
print('independently checked',sum(x['status']=='OK'for x in rows),'valid out of',len(rows))
