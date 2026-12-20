"""Combine only verified bounds. The 25 historical bounds are reused, not re-proved."""
from pathlib import Path
from decimal import Decimal as D
import csv,sys,hashlib,shutil
root=Path(__file__).resolve().parent
def read(path):
 with path.open() as f:return {r['case']:r for r in csv.DictReader(f)}
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
 old=read(root/'s03_915_cases.csv')
 out=root/'selected';out.mkdir(exist_ok=True)
 data={}
 for name in ('proof','adaptive','persp','triproof','augment','marginal','certified'):
    if (root/name/'verified.csv').is_file():
       data[name]=read(root/name/'verified.csv')
 rows=[];prev=now=D(0)
 for key,v in sorted(old.items()):
    scores={'historical':D(v['upper'])};prev+=scores['historical']
    for name,run in data.items():
      if key in run:
        r=run[key];assert r['input_sha']==v['input_sha256'] and r['nums_sha']==sha(root/name/(key+'.nums'))
        scores[name]=D(r['upper'])
    best=min(scores,key=scores.get)
    if len(scores)>1 and v['branch']=='tight':
       pick=min((k for k in scores if k!='historical'),key=scores.get)
       for ext in ('.nums','.out','.log'):
           source=root/pick/(key+ext);dest=out/(key+ext)
           if source.is_file():shutil.copy2(source,dest)
    val=scores[best];now+=val
    rows.append(dict(case=key,branch=v['branch'],v11=v['v11'],best_source=best,best_bound=val,
         gap=val-D(v['v11']),reduction=scores['historical']-val,**scores))
 assert len(rows)==25 and prev==D('917.639359835372')
 with (root/'merged_s03.csv').open('w')as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
    w.writeheader();w.writerows(rows)
 for r in rows:
    if r['reduction']>0:print(r['case'],r['best_source'],r['best_bound'],r['reduction'])
 print('historical upper',prev,'new upper',now,'reduction',prev-now)
if __name__=='__main__':main()
