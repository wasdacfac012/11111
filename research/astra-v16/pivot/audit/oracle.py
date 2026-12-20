"""Offline only, sealed to 50 previously released ordinary cases from BlindC."""
from pathlib import Path
import csv,json,hashlib,math,statistics,sys
from collections import Counter,defaultdict
from decimal import Decimal as D,getcontext
getcontext().prec=48
here=Path(__file__).resolve().parent
root=here.parents[1]
v=root/'validation'
reg=v/'BlindC'
inputs=Path(sys.argv[1])if len(sys.argv)>1 else root.parent/'scratch/Astra_research/reproduce'
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def write(name,rows):
 with (here/name).open('w',newline='')as out:
  w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def milli(s):return int(D(s.decode())*1000)
def entropy(paths):
 # One symbol per source including virtual start n and virtual end n.
 n=len(paths[0]);hist=[Counter()for _ in range(n+1)]
 for path in paths:
  for x,y in zip([n]+path,path+[n]):hist[x][y]+=1
 return sum(-f/len(paths)*math.log2(f/len(paths)) for freq in hist for f in freq.values())/(n+1)
def disparity(a,b):
    return 1.-len(set(zip(a,a[1:]))&set(zip(b,b[1:])))/(len(a)-1)
def ranks(xs):
 d=defaultdict(list);out=[None]*len(xs)
 for i,j in enumerate(sorted(range(len(xs)),key=xs.__getitem__)):d[xs[j]].append((i,j))
 for pairs in d.values():
  for _,j in pairs:out[j]=statistics.mean(i for i,_ in pairs)
 return out
def corr(x,y):
 if len(set(x))<2 or len(set(y))<2:return None
 return round(statistics.correlation(x,y),7)
names=json.loads((reg/'meta.json').read_text())['names']
cases={i:r['family']for r in csv.DictReader((v/'V16c_ordinary.csv').open()) if (i:=r['case']).split('/')[0] in ('V-470256139','V-631982047')}
targets={names[i]for i in cases}
assert len(cases)==len(targets)==50
overlap=[]
for f in ('validation/BlindC','validation/Blind','validation/BlindB','validation/S03','validation/HistoryC','ordertrial/results','rotation/results','rotation/dev_regression','v16e/regression'):
 p=root/f/'meta.json'
 if not p.exists():continue
 old=json.loads(p.read_text())['names']
 num=len(targets&set(old.values()))
 overlap.append(dict(archive=f,inputs=len(old),matched=num))
 assert num==(50 if f.endswith('BlindC')else 0)
write('coverage.csv',overlap)
rows=[];meta=[]
for name,family in sorted(cases.items()):
 p=inputs/(name+'.in')
 assert digest(p)==names[name]
 a=p.read_bytes().splitlines()
 n,k,cap=map(int,a[0].split());e=int(a[3*n+1])
 jobs=[x.split()for x in a[1:n+1]]
 mats=[[x.split()for x in a[t*n+1:(t+1)*n+1]]for t in (1,2)]
 pred=[tuple(map(int,x.split()))for x in a[3*n+2:3*n+2+e]]
 windows=[tuple(map(int,x.split()))for x in a[-n:]]
 order=[];scores=[];times=[]
 for side in ('baseline','candidate'):
  for rd in (1,2):
   stem=reg/'runs'/('%03d-%d-%s'%(sorted(names).index(name),rd,side))
   r=json.loads(stem.with_suffix('.json').read_text())
   f=stem.with_suffix('.out')
   assert (r['case'],r['version'],r['round'],r['status'],r['output'],r['seed'])==(name,side,rd,'OK',digest(f),[15076213,21845899][rd-1])
   o=[int(v)-1 for v in f.read_text().split()]
   assert sorted(o)==list(range(n))
   pos={x:t+1 for t,x in enumerate(o)}
   assert all(pos[x-1]<pos[y-1]for x,y in pred)
   assert all(lo<=pos[x]<=hi for x,(lo,hi)in enumerate(windows))
   rest=cost=quality=0
   for i in reversed(o):
    q,t,fee,price=jobs[i]
    quality+=milli(q);cost+=int(t)*(rest+int(price));rest+=int(fee)
   cost+=rest*k
   gain,risk=[sum(milli(m[x][y])for x,y in zip(o,o[1:]))for m in mats]
   z=D(100)*(quality+gain)/(quality+100000*(n-1))*(-D(cost)/cap-D(risk)/500000).exp()
   assert cost<=cap and (cost,gain,risk)==(r['cost'],r['gain'],r['risk'])and abs(z-D(r['points']))<=D('5.01e-11')
   order.append(o);scores.append(D(r['points']));times.append(r['wall'])
   meta.append(dict(case=name,sha256=names[name],version=side,round=rd,seed=r['seed'],outpath=str(f.relative_to(root)),route_hash=r['output'],points=r['points'],bill=cost,gain=gain,risk=risk,wall=r['wall']))
 b1,b2,c1,c2=scores
 b=(b1+b2)/2;c=(c1+c2)/2;t=max(c1,c2);o=max(scores)
 ab=(max(b1,c1)+max(b2,c2))/2
 rows.append(dict(case=name,panel=name.split('/')[0],family=family,n=n,distinct=len(set(map(tuple,order))),H_b=entropy(order[:2]),H_c=entropy(order[2:]),H_all=entropy(order),arc_diff_c=disparity(*order[2:]),b_abs=abs(b1-b2),c_abs=abs(c1-c2),range_all=max(scores)-min(scores),b1=b1,b2=b2,c1=c1,c2=c2,base=b,cand=c,base_best=max(b1,b2),cand_best=t,same_seed=ab,oracle=o,restart=t-c,switch=ab-c,all_gain=o-c,extra_after_restart=o-t,extra_after_switch=o-ab,oracle_gap=915/25-float(o),c_wall=sum(times[2:]),all_wall=sum(times)))
write('routes.csv',meta)
for r in rows:del r['oracle_gap']
write('oracle.csv',rows)
allrows=[];assoc=[]
for group,values in [('all',rows)]+[(key,[r for r in rows if r[k]==key])for k in ('panel','family')for key in sorted(set(r[k]for r in rows))]+[(f'n{a}-{b}',[r for r in rows if a<=r['n']<=b])for a,b in [(1,249),(250,399),(400,500)]]:
 stat=dict(group=group,cases=len(values),distinct=sum(r['distinct']for r in values))
 for k in ('H_b','H_c','H_all','arc_diff_c','b_abs','c_abs','range_all','c_wall','all_wall'):
  stat['mean_'+k]=round(statistics.mean(float(v[k])for v in values),8)
 for k in ('base','cand','base_best','cand_best','same_seed','oracle','restart','switch','all_gain','extra_after_restart','extra_after_switch'):
  stat[k]=sum(r[k]for r in values)/(2 if group=='all' else 1)
 stat['restart_win']=sum(r['restart']>0 for r in values);stat['algo_win_after_restart']=sum(r['extra_after_restart']>0 for r in values)
 allrows.append(stat)
 for x,y in [('n','H_c'),('n','c_abs'),('H_c','c_abs'),('n','H_b'),('n','b_abs'),('H_b','b_abs'),('n','H_all'),('n','range_all'),('H_all','range_all'),('n','all_gain')]:
  u=[float(r[x])for r in values];w=[float(r[y])for r in values]
  assoc.append(dict(group=group,n=len(values),x=x,y=y,pearson=corr(u,w),spearman=corr(ranks(u),ranks(w))))
write('groups.csv',allrows);write('correlations.csv',assoc)
for x,y in [('n','H_c'),('n','c_abs'),('H_c','c_abs')]:
 def residual(r,k):return float(r[k])-statistics.mean(float(z[k])for z in rows if r['family']==z['family'])
 print('family-centered Pearson',x,y,corr([residual(r,x)for r in rows],[residual(r,y)for r in rows]))
print('distinct counts',dict(Counter(r['distinct']for r in rows)))
print('ranked restart losses',[(r['case'],r['family'],str(r['c_abs']))for r in sorted(rows,key=lambda r:-r['c_abs'])[:4]])
print('both V16c runs over 4.30 s',sum(r['c_wall']>4.30 for r in rows))
print('approx target gap',D(915)-allrows[0]['oracle'])
active=[r for r in rows if r['H_c']>0]
print('nonidentical V16c pairs',len(active))
for x,y in [('n','H_c'),('n','c_abs'),('H_c','c_abs')]:
 u=[float(r[x]) for r in active]; w=[float(r[y]) for r in active]
 print('active Pearson and Spearman',x,y,corr(u,w),corr(ranks(u),ranks(w)))
print('share of restart, chains',sum(r['restart'] for r in rows if r['family']=='chains')/sum(r['restart'] for r in rows))
print('share of restart, n>=400',sum(r['restart'] for r in rows if r['n']>=400)/sum(r['restart'] for r in rows))
