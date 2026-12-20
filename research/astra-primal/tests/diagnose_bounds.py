"""Independent off-clock certificate; anchors only from the named control output."""
import argparse,csv,subprocess as sp
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);p.add_argument('run',type=Path);p.add_argument('joint',type=Path);p.add_argument('out',type=Path)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
rows=list(csv.DictReader((a.run/'runs.csv').open()))
data={}
for r in rows:
 if r['version']=='control' and r['status']=='OK':
  slot=data.setdefault(r['case'],[]);slot.append(r)
def work(k):
 good=max(data[k],key=lambda r:float(r['score']))
 path=a.inputs/(k+'.in');w=a.run/f"R{good['round']}_{k}_control.out"
 at=[]
 for mu in (1000000,4000000):
  err=a.out/f'{k}_{mu}.log';out=a.out/f'{k}_{mu}.txt'
  with path.open('rb') as h,err.open('wb') as e,out.open('wb') as f:
   try:
    ret=sp.run(['prlimit','--as=268435456:268435456','--',str(a.joint.resolve()),str(w),'10','24','0','0','42',str(mu),'2.15'],stdin=h,stdout=f,stderr=e,timeout=8)
    msg='OK' if ret.returncode==0 else f'EXIT{ret.returncode}'
   except sp.TimeoutExpired:msg='TIME'
  if msg=='OK':
   x=out.read_text().split()
   if len(x)<20:msg='SHORT'
   elif float(x[18])+6e-10<float(good['score']):raise AssertionError((k,x,good))
   else:at.append((float(x[18]),mu,x[4],x[3],x[17],x[19]))
  if mu==1000000 and msg=='OK' and int(x[3])-int(x[4])>int(x[3])//1000:break
 edge=[float(r['root_ub']) for r in rows if r['case']==k and r['root_ub']]
 if edge:at.append((min(edge),0,'','','',''))
 t=min(at) if at else (100.,0,'','','','')
 return dict(case=k,control_used=good['score'],control_round=good['round'],certified_ub=t[0],gap_to_control=t[0]-float(good['score']),eta_million=t[1],bill=t[2],budget=t[3],plain_ub=t[4],seconds=t[5],source='Joint' if t[1] else 'Frozen prefix' if edge else 'trivial')
with ThreadPoolExecutor(max_workers=2) as ex:l=list(ex.map(work,sorted(data)))
with (a.out/'bounds.csv').open('w',newline='') as f:
 wr=csv.DictWriter(f,list(l[0]));wr.writeheader();wr.writerows(l)
print('cases',len(l),'sum',sum(r['certified_ub'] for r in l),'gap_sum',sum(r['gap_to_control'] for r in l))
