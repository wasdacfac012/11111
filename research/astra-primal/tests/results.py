"""Merge official scores, rerun an independent fixed-point route audit, summarize paired runs."""
import argparse,csv,decimal,hashlib,math,re,statistics
from collections import Counter,defaultdict
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('base',type=Path);p.add_argument('output',type=Path)
a=p.parse_args();base=a.base.resolve();out=a.output;out.mkdir(parents=True,exist_ok=True)
S03={}
blind_ub={}
BFILE=base/'bounds_blind/bounds.csv'
if BFILE.exists():
 with BFILE.open() as g: blind_ub={r['case']:r['certified_ub'] for r in csv.DictReader(g)}
with (base/'input/Astra_V11_逐题对照.csv').open(encoding='utf-8-sig') as f:
 for r in csv.DictReader(f):
  if r['试卷']=='S03':S03[r['题号']]=r
regs=re.compile(rb'^[0-9]{1,10}$')
def fixed(b):
 x,sep,y=b.partition(b'.')
 return int(x or b'0')*1000+int((y+b'000')[:3])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit(inp,raw_out):
 buf=inp.read_bytes().split();n,I,B=map(int,buf[:3]);j=[buf[x:x+4]for x in range(3,3+4*n,4)]
 q=[fixed(x[0]) for x in j];o=[int(x[1])for x in j];pin=[int(x[2])for x in j];pout=[int(x[3])for x in j]
 ts=raw_out.read_bytes().split()
 assert len(ts)==n and all(regs.fullmatch(x) for x in ts),(inp,raw_out,'syntax')
 seq=[int(x)-1 for x in ts];assert sorted(seq)==list(range(n)),(inp,raw_out,'permutation')
 pos=[0]*n
 for i,jj in enumerate(seq):pos[jj]=i
 offset=3+4*n;a=offset+2*n*n;m=int(buf[a]);a+=1
 for k in range(m):
  i,jj=int(buf[a+2*k])-1,int(buf[a+2*k+1])-1
  assert pos[i]<pos[jj],(inp,raw_out,'precedence')
 a+=2*m;width=0;complete=0
 for i in range(n):
  l,h=int(buf[a+2*i])-1,int(buf[a+2*i+1])-1
  assert l<=pos[i]<=h,(inp,raw_out,'window')
  width+=h-l+1;complete+=l==0 and h==n-1
 ow=I;C=G=R=0
 for t,i in enumerate(seq):
  C+=ow*pin[i]+o[i]*pout[i];ow+=o[i]
  if t+1<n:
   k=offset+i*n+seq[t+1]
   G+=fixed(buf[k]);R+=fixed(buf[k+n*n])
 assert C<=B,(inp,raw_out,'budget')
 D=decimal.Decimal
 with decimal.localcontext() as ctx:
  ctx.prec=44
  den=sum(q)+100000*(n-1)
  fit=(D(sum(q)+G)/den if den else D(1))*100*(-D(C)/B-D(R)/500000).exp()
 return dict(n=n,edge_count=m,width=width/(n*n),all_full=int(complete==n),C=C,B=B,G=G,R=R,exactscore=str(fit))
entries=[];pair_rows=[]; run_summary=[]
for rdir in sorted(base.glob('formal_*')):
 if not (rdir/'runs.csv').is_file():continue
 m=rdir.name.removeprefix('formal_')
 group,arm=next((g,m[len(g)+1:]) for g in ('blind','edge','historical_S03','historical_I','blind2') if m.startswith(g+'_'))
 p0=base/group/'inputs';mf={};ncase=Counter()
 if (base/group/'manifest.csv').exists():
  with (base/group/'manifest.csv').open() as f:mf={x['case']:x for x in csv.DictReader(f)}
 required={name:dig for dig,name in map(str.split,(rdir/'input_sha256.txt').read_text().splitlines())}
 hcache={}
 for r in csv.DictReader((rdir/'runs.csv').open()):
  inp=p0/(r['case']+'.in')
  if r['case'] not in hcache:
   hcache[r['case']]=sha(inp)
   assert hcache[r['case']]==required[inp.name],inp
  r['suite']=group;r['algorithm']=arm;r['input_sha256']=hcache[r['case']]
  r['case_type']=mf.get(r['case'],{}).get('type',S03.get(r['case'],{}).get('分支',''))
  r['case_reward']=mf.get(r['case'],{}).get('reward','')
  r['output_sha256']='';r['verified']='failure-zero'
  f=rdir/f"R{r['round']}_{r['case']}_{r['version']}.out"
  if r['status']=='OK':
   result=audit(inp,f); r.update(result)
   assert abs(float(r['score'])-float(r['exactscore']))<5.2e-11,(r,f)
   r['output_sha256']=sha(f); r['verified']='official+independent'
  ncase[r['case']]+=1
  entries.append(r)
 assert set(ncase.values())=={4}
G=defaultdict(dict)
for r in entries:G[(r['suite'],r['algorithm'],r['case'],r['round'])][r['version']]=r
for (g,al,k,t),e in sorted(G.items()):
 assert set(e)=={'control','candidate'}
 a1,a0=e['candidate'],e['control']
 b=a1.get('root_ub','')
 if g=='historical_S03': b=S03[k]['S03已核上界']
 if g=='blind' and k in blind_ub: b=blind_ub[k]
 if b: assert float(b)+6e-10>=max(float(a1['score']),float(a0['score'])),(g,al,k,b,a1['score'],a0['score'])
 warm=a1['warm_score']
 pair_rows.append(dict(suite=g,algorithm=al,case=k,round=t,seed=a0['seed'],case_type=a0['case_type'],case_reward=a0['case_reward'],
   n=a0.get('n',a1.get('n','')),edge_count=a0.get('edge_count',a1.get('edge_count','')),window_volume=a0.get('width',a1.get('width','')),
   control_status=a0['status'],candidate_status=a1['status'],control=a0['score'],candidate=a1['score'],delta=float(a1['score'])-float(a0['score']),
   warm_status=a1['warm_status'],warm=warm,postopt_gain=float(a1['score'])-float(warm) if warm and a1['status']=='OK' else '',
   ub=b,ub_gap=float(b)-float(a1['score']) if b and a1['status']=='OK' else '', control_wall=a0['wall'],candidate_wall=a1['wall'],
   control_rss_kib=a0['rss_kib'],candidate_rss_kib=a1['rss_kib'],candidate_stage_seconds=a1['stage2'],candidate_nodes=a1['nodes'], details=a1['details']))
def dump(name,rows):
 if not rows:return
 fields=list(dict.fromkeys(k for x in rows for k in x))
 with (out/name).open('w',newline='') as f:w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)
dump('runs_audited.csv',entries);dump('comparison.csv',pair_rows)
F=defaultdict(list)
for row in pair_rows:F[row['suite'],row['algorithm']].append(row)
for (g,al),rows in sorted(F.items()):
 rounds=defaultdict(list);bycase=defaultdict(list)
 for r in rows: rounds[r['round']].append(r);bycase[r['case']].append(r['delta'])
 sizes=list(map(len,rounds.values()))
 l=len(rounds); d=[sum(x)/len(x) for x in bycase.values()]
 ss=lambda fld:sum(float(r[fld]) for r in rows)/l
 U=[float(r['ub_gap']) for r in rows if r['ub_gap']!='']
 W=[float(r['postopt_gain']) for r in rows if r['postopt_gain']!='']
 row=dict(suite=g,algorithm=al,cases=len(bycase),rounds=l,control=ss('control'),candidate=ss('candidate'),delta=sum(d),
  delta_r1=sum(r['delta']for r in rounds['1']),delta_r2=sum(r['delta']for r in rounds['2']),
  win=sum(x>1e-8 for x in d),tie=sum(abs(x)<=1e-8 for x in d),loss=sum(x< -1e-8 for x in d),
  control_fail=sum(r['control_status']!='OK'for r in rows),candidate_fail=sum(r['candidate_status']!='OK'for r in rows),
  warm_gain=sum(W)/l,warm_improved=sum(w>1e-8 for w in W),warm_comparable=len(W),
  ub_known=len(U),ub_mean_gap=statistics.mean(U) if U else '',
  candidate_max_wall=max(float(r['candidate_wall'])for r in rows),candidate_peak_rss=max(int(r['candidate_rss_kib'])for r in rows))
 run_summary.append(row)
dump('summary.csv',run_summary)
print('independently checked',sum(r['verified']=='official+independent' for r in entries),'of',len(entries),'runs')
for x in run_summary:
 print(' | '.join(str(x[k]) if type(x[k])!=float else f'{x[k]:.6f}' for k in x))
