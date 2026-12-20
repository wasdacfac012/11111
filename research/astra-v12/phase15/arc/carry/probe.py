import csv,json,sys,subprocess,math,tempfile,os
from pathlib import Path
d=Path(__file__).resolve().parent;root=d.parents[2]
def get(p):return [int(t)-1 for t in p.read_text().split()]
def samples(case):
 new=case.startswith('S03-')
 if new:inp=root/'phase15/s03'/(case+'.in');anchor=root/'phase15/bench/dev/r1'/(case+'.fused.out')
 else:inp=root/'phase12/dev/inputs'/(case+'.in');anchor=root/'phase12/dev_baseline/r1'/(case+'.baseline.out')
 others={'cold':d.parent/'cold'/(case+'.out'),'arrival':d.parent/'arrival'/(case+'.out')}
 if new:
  for r in [1,2]:
   others[f'old{r}']=root/'upload15/Primal/formal_historical_S03_macro'/f'R{r}_{case}_control.out'
 return inp,anchor,others
def stats(x,y,lane,rev):
 if rev:x=x[::-1];y=y[::-1]
 p=[x.index(i)for i in range(len(x))];q=[y.index(i)for i in range(len(y))]
 d=[0]*len(y);m=-1
 for i in y:d[i]=m;m=max(m,p[i])
 lags=[0]*(max(lane)+1);eager=0;peaks=[];times=0;bad=0
 for t,i in enumerate(x):
  lags=[0]*len(lags)
  for j in x[:t+1]:
   if d[j]>t:lags[lane[j]]+=1
  v=math.prod(z+1 for z in lags);peaks.append(v)
  bad+=v>16384;times+=v//(1+lags[lane[i]])
 return dict(shared=len(set(zip(x,x[1:]))&set(zip(y,y[1:]))),peak=max(peaks),zones=bad,sets=times)
def main():
 rows=[]
 with tempfile.TemporaryDirectory()as td:
  geo=Path(td)/'geo'
  for row in csv.DictReader(open(d.parent/'cold.csv')):
   c=row['case'];inp,anch,others=samples(c)
   subprocess.run([sys.argv[1],str(anch),'0','.0000001',str(geo)],input=inp.read_bytes(),capture_output=True,check=True)
   lane=list(map(int,geo.read_text().splitlines()[0].split()))
   for desc,o in others.items():
    for rev in [0,1]:
     v=stats(get(anch),get(o),lane,rev);rows.append(dict(case=c,source=desc,rev=rev,**v))
     if c in ['S03-03','S03-06','S03-17']: print(c,desc,rev,v,flush=True)
 with open(d/'probe.csv','w')as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
