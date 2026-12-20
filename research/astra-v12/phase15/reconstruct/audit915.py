"""Offline feasibility diagnostics. This script neither generates nor supplies routes."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import csv,itertools,sys,hashlib,json
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).parent
TARGET=D("915")
getcontext().prec=42
EPS=D("0.00000000005")
with (ROOT/'old/Astra_V11_逐题对照.csv').open(encoding='utf-8-sig') as f:
 r0=[x for x in csv.DictReader(f) if x['试卷']=='S03']
with (ROOT/'old/Astra_V11_上界复核.csv').open(encoding='utf-8-sig') as f:
 b0={x['题号']:x for x in csv.DictReader(f) if x['题号'].startswith('S03-')}
manifest=(ROOT/'phase13/s03_recovery/S03.sha256').read_bytes()
locked={name:sha for sha,name in map(str.split,manifest.decode().splitlines())}
assert len(locked)==len(r0)==len(b0)==25
cases=[]
for r in r0:
 key=r['题号']; b=b0[key]; assert r['输入SHA256']==locked[key+'.in']
 upper=D(r['S03已核上界'])
 assert upper==D(b['离线已核上界'])
 scores=[D(r[s+'_'+t])for s in ('V10','V11')for t in ('第一轮','第二轮')]
 assert all(r[s+'_'+t+'状态']=='OK' for s in ('V10','V11')for t in ('第一轮','第二轮'))
 base=sum(scores[2:])/2
 assert base==D(r['V11_均分'])
 assert max(scores)<=upper+EPS
 assert abs(upper-base-D(r['上界减V11']))<=EPS
 slim=max(D(0),upper-base)
 cases.append(dict(case=key,n=int(r['任务数']),branch=r['分支'],window_ratio=r['平均窗宽比'],v11_r1=scores[2],v11_r2=scores[3],v11=base,upper=upper,gap=upper-base,capacity=slim,historical_four_run_max=max(scores),input_sha256=locked[key+'.in']))
assert len({c['case'] for c in cases})==25
def aggregate(rows,key):return sum((r[key]for r in rows),D(0))
def save(name,rows):
 with (HERE/name).open('w',encoding='utf-8',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
total=aggregate(cases,'v11')
u=aggregate(cases,'upper')
cap=aggregate(cases,'capacity')
need=TARGET-total
print('Target:',TARGET,'V11:',total,'Upper:',u,'Needed:',need,'Max slack:',u-TARGET,'Fraction needed (%):',100*need/(u-total))
print('R1:',aggregate(cases,'v11_r1'),'R2:',aggregate(cases,'v11_r2'),'MaxV10/V11 across 4 runs:',aggregate(cases,'historical_four_run_max'))
print('Manifest SHA256:',hashlib.sha256(manifest).hexdigest(),'25 reference hashes matched, 25 historical upper tables matched. This does not re-prove the historical upper bounds.')
rank=sorted(cases,key=lambda c:-c['capacity'])
def minimum(rows,req):
 if req<=0:return 0
 tally=D(0)
 for i,r in enumerate(rows,1):
  tally+=r['capacity']
  if tally>=req:return i
 return None
for i,r in enumerate(rank):
 r['upper_rank']=i+1
 r['top_cumulative']=aggregate(rank[:i+1],'capacity')
 r['cover_target_if_equal_fraction']=r['capacity']*need/cap
save('s03_915_cases.csv',rank)
lem=minimum(rank,need)
print('Minimum improved cases:',lem, 'top11 cap:',rank[10]['top_cumulative'],'top12 cap:',rank[11]['top_cumulative'])
grps=['lattice','flat','free','ideals','tight','narrow','small']
out=[]
for k in range(1,len(grps)+1):
 for subset in itertools.combinations(grps,k):
  rows=[r for r in rank if r['branch'] in subset]
  capacity=aggregate(rows,'capacity')
  required=max(D(0),need-(cap-capacity))
  entry=dict(group='+'.join(subset),n=len(rows),group_v11=aggregate(rows,'v11'),group_upper=aggregate(rows,'upper'),capacity=capacity,necessary_gain_even_if_rest_optimal=required,min_improved_cases=minimum(rows,required),max_sum_if_this_group_frozen=total+(cap-capacity),max_sum_if_only_this_group_improves=total+capacity)
  out.append(entry)
  if k<=2 or (k==3 and subset[:2]==('lattice','flat')):print('Group:',entry['group'], 'n=',len(rows),'cap=',capacity,'minGain=',required,'minN=',entry['min_improved_cases'],'maxOnly=',entry['max_sum_if_only_this_group_improves'])
save('s03_915_groups.csv',out)
print('Robustness check: top 11 cap + V11 + 25 × printed one-shot tolerance=',rank[10]['top_cumulative']+total+25*EPS)
print('If at most 12 improve, required fraction of top-12 slack:',need/rank[11]['top_cumulative'])
print('If lattice + flat only,' ,total+aggregate([r for r in rank if r['branch'] in ('lattice','flat')],'capacity'))
print('If known caps reduced by more than',u-TARGET,', S03 target excluded.')
