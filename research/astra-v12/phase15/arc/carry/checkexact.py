import csv,json,math,os,subprocess,sys,tempfile,time,resource
from pathlib import Path
D=Path(__file__).resolve().parent;root=D.parents[2];sys.path.insert(0,str(root/'phase12'))
from benchmark import read_problem,score_order
from small_exact import mk,encode
from itertools import permutations
os.sched_setaffinity(0,{2})
def save(fn,rows):
 with open(D/(fn+'.csv'),'w')as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
def run(ex,wit,p,inp,mode,geometry=None):
 t=time.perf_counter();r=subprocess.run([ex,str(wit),str(mode),'3.95']+([str(geometry)]if geometry else[]),input=inp,capture_output=True,check=True,timeout=4.3,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20)))
 dt=time.perf_counter()-t;info=json.loads(r.stderr.splitlines()[-1]);X=[int(x)-1 for x in r.stdout.split()]
 assert sorted(X)==list(range(p.n));pos={x:t for t,x in enumerate(X)};assert all(a<=pos[i]<=b for i,(a,b)in enumerate(p.win))and all(pos[i]<pos[j]for i,j in p.edges)
 result=score_order(p,X,exact=True)
 assert result['cost']<=p.budget and abs(float(result['score'])-info['score'])<1e-9
 info.update(wall=dt,mode=mode,actual=str(result['score']))
 return info,r.stdout.decode()
def check(ex,name):
 rows=[]
 with tempfile.TemporaryDirectory()as td:
  wit=Path(td)/'w';geo=Path(td)/'g'
  for i in range(112):
   p,w=mk(657030+i);wit.write_text(' '.join(str(t+1)for t in w));H=sum(p.quality)+sum(p.gain[a][b]for a,b in zip(w,w[1:]))
   def wt(a,b):
    z=p.budget*(500000*p.gain[a][b]-H*p.risk[a][b]);d=H*500000
    return z
   os.environ["PROD"]=str([3,7,14,31,64][i%5])
   for rev in [0,1]:
    st,_=run(ex,wit,p,encode(p),rev,geo)
    lines=geo.read_text().splitlines();lanes=list(map(int,lines[0].split()));caps=[list(map(int,l.split()))for l in lines[1:]]
    scan=w[::-1] if rev else w;rank={x:t for t,x in enumerate(scan)}
    best=None;valid=0
    cond=[]
    for t,y in enumerate(scan):
     for b in range(st['k']):
      selected=[x for x in scan[:t] if lanes[x]==b]
      if len(selected)>caps[t][b]:cond.append((selected[len(selected)-caps[t][b]-1],y))
    for P in permutations(range(p.n)):
     pos={x:t for t,x in enumerate(P)}
     if any(not a<=pos[i]<=b for i,(a,b)in enumerate(p.win))or any(pos[i]>=pos[j] for i,j in p.edges):continue
     y=P[::-1] if rev else P
     # At scan t, all previously unserved tasks outside caps must precede scan[t].
     if any((pos[a]<pos[b])==bool(rev)for a,b in cond):continue
     value=sum(wt(a,b)for a,b in zip(P,P[1:]))-H*500000*sum(p.out[a]*p.pin[b] for t,a in enumerate(P)for b in P[t+1:])
     valid+=1
     if best is None or value>best:best=value
    assert st['maximum']==best and st['passes']==1,(i,rev,lanes,caps,st,best)
    rows.append(dict(seed=i+657030,valid=valid,perms=math.factorial(p.n),**st))
 save(name+'_small',rows);print('PASS',len(rows),sum(t['perms']for t in rows),sum(t['valid']for t in rows),flush=True)
def dev(ex,name):
 os.environ.pop("PROD",None);rows=[];dest=D/name;dest.mkdir(exist_ok=True)
 for row in csv.DictReader(open(D.parent/'cold.csv')):
  case=row['case'];n=int(row['n'])
  if case.startswith('S03-'):inp=root/'phase15/s03'/(case+'.in');wit=root/'phase15/bench/dev/r1'/(case+'.fused.out')
  else:inp=root/'phase12/dev/inputs'/(case+'.in');wit=root/'phase12/dev_baseline/r1'/(case+'.baseline.out')
  p=read_problem(inp)
  for mode in [0,1]:
   st,out=run(ex,wit,p,inp.read_bytes(),mode)
   (dest/(case+'-'+str(mode)+'.out')).write_text(out)
   rows.append(dict(case=case,**st))
   print(case,mode,st['gain'],st['first'],st['sec'],flush=True)
  save(name+'_dev',rows)
if __name__=='__main__':
 check(sys.argv[1],sys.argv[2]);dev(sys.argv[1],sys.argv[2])
