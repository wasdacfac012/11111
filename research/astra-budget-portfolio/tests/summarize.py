import csv,sys,subprocess as sp,re,hashlib,decimal,math
from collections import defaultdict,Counter
from pathlib import Path
root=Path(sys.argv[1]);scorer=Path(sys.argv[2]).resolve();prefix=sys.argv[3]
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
rows=[]
for sub in ['blind','edge','transfer']:
 f=root/('formal_'+sub)/'runs.csv'
 if not f.exists():continue
 x=list(csv.DictReader(f.open()));cases=defaultdict(dict)
 inputs=root/sub/'inputs' if sub!='transfer'else root/'transfer_blind'/'inputs'
 manifest={r['case']:r for r in csv.DictReader((inputs.parent/'manifest.csv').open())}
 want={n:h for h,n in map(str.split,(f.parent/'input_sha256.txt').read_text().splitlines())}
 for r in x:
   r['suite']=sub
   case=r['case'];i=inputs/(case+'.in')
   assert hashlib.sha256(i.read_bytes()).hexdigest()==want[i.name]==manifest[case]['sha256']
   o=f.parent/f"R{r['round']}_{case}_{r['version']}.out"
   if r['status']=='OK':
      au=audit(i,o)
      assert abs(float(au['exact_score'])-float(r['score']))<5.1e-11,(case,r,au)
      r.update(au)
   else:assert float(r['score'])==0
   r['case_type']=manifest[case]['type'];r['same_input_sha256']=want[i.name];rows.append(r)
   cases[r['round'],case][r['version']]=r
 assert set(len(y)for y in cases.values())=={2}
 print(sub,len(x),Counter(r['status']for r in x),'max time',max(float(r['wall'])for r in x),'max rss',max(int(r['rss_kib'])for r in x))
 def tot(rr,arm):return sum(float(y[arm]['score'])for (t,k),y in cases.items()if t==rr)
 for rr in ['1','2']:print(rr,tot(rr,'control'),tot(rr,'candidate'),tot(rr,'candidate')-tot(rr,'control'))
 print('averages',(tot('1','control')+tot('2','control'))/2,(tot('1','candidate')+tot('2','candidate'))/2)
 v=[y['candidate']for y in cases.values()]
 exact_warm=[float(r['score'])-float(r['warm_score'])for r in v if r['warm_score'] and r['status']=='OK']
 print('warm mean sum gain',sum(exact_warm)/2,'changed',sum(x>1e-8 for x in exact_warm),'warm max',max(exact_warm,default=0.))
 dd=defaultdict(float)
 for (_,k),y in cases.items():dd[k]+=float(y['candidate']['score'])-float(y['control']['score'])
 print('W/T/L',sum(v>2e-8 for v in dd.values()),sum(abs(v)<=2e-8 for v in dd.values()),sum(v< -2e-8 for v in dd.values()))
 for k in ['trials','accepted','paired','crosswin','rescued','supported_bands','other_bands','admissible_memberships','legal','arc_hit']:print(k,sum(int(dict(t.split('=',1)for t in r['details'].split() if '='in t).get(k,0))for r in v))
pairs=[]
tmp=defaultdict(dict)
for r in rows:tmp[r['suite'],r['case'],r['round']][r['version']]=r
for (suite,case,rr),d in sorted(tmp.items()):
 a,b=d['control'],d['candidate'];warm=float(b['warm_score'])if b['warm_score']else None
 pairs.append(dict(suite=suite,case=case,round=rr,seed=a['seed'],case_type=a['case_type'],n=a.get('n',b.get('n','')),control=a['score'],candidate=b['score'],
   paired_delta=float(b['score'])-float(a['score']),control_status=a['status'],candidate_status=b['status'],
   warm_score=b['warm_score'],postopt_delta=float(b['score'])-warm if warm is not None and b['status']=='OK'else '',
   control_wall=a['wall'],candidate_wall=b['wall'],control_rss_kib=a['rss_kib'],candidate_rss_kib=b['rss_kib'],metrics=b['details']))
for suffix,rs in [('_runs.csv',rows),('_comparison.csv',pairs)]:
 if rs:
  with Path(prefix+suffix).open('w',newline='')as f:
   w=csv.DictWriter(f,list(dict.fromkeys(k for r in rs for k in r)));w.writeheader();w.writerows(rs)
print('independent audit',sum(r['status']=='OK'for r in rows),'of',len(rows))
