import os,csv,subprocess,resource,time,json,sys
from pathlib import Path
os.sched_setaffinity(0,{2});root=Path(__file__).resolve().parents[2];D=root/'phase15/arc'
sys.path.insert(0,str(root/'phase12'))
from benchmark import score_order, read_problem
def run(ex,name,passnum='2',width='1024',warm=False):
 result=[]
 meddir=D/name;meddir.mkdir(exist_ok=True)
 rows=list(csv.DictReader(open(D/'dev.csv')))
 for row in rows:
  case=row['case']
  if not (2<=int(row['width'])<=16):continue
  if case.startswith('S03-'):inp=root/'phase15/s03'/(case+'.in');wit=root/'phase15/bench/dev/r1'/(case+'.fused.out')
  else:inp=root/'phase12/dev/inputs'/(case+'.in');wit=root/'phase12/dev_baseline/r1'/(case+'.baseline.out')
  p=read_problem(inp);seq=[int(x)-1 for x in wit.read_text().split()];ref=score_order(p,seq,exact=True)['score']
  args=[ex,width,passnum,'3.90','65000']
  if warm:args.append(str(wit))
  out=meddir/(case+'.out');err=meddir/(case+'.err');t=time.perf_counter()
  status='ok';val=0;meta={}
  with open(inp)as f,open(out,'w')as o,open(err,'w')as e:
   try:r=subprocess.run(args,stdin=f,stdout=o,stderr=e,timeout=4.3,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20)))
   except subprocess.TimeoutExpired:status='timeout'
  dt=time.perf_counter()-t
  if status=='ok' and r.returncode:status='error'+str(r.returncode)
  if status=='ok':
   try:
    sol=[int(x)-1 for x in out.read_text().split()];meta=json.loads(err.read_text().splitlines()[-1]);st=score_order(p,sol,exact=True)
    assert st['cost']<=p.budget and sorted(sol)==list(range(p.n));pos={x:t for t,x in enumerate(sol)}
    assert all(pos[i]<pos[j]for i,j in p.edges)and all(a<=pos[i]<=b for i,(a,b)in enumerate(p.win))
    assert abs(float(st['score'])-float(meta['score']))<1e-8
    val=st['score']
   except Exception as e:
    print('invalid',e);status='invalid'
  data=dict(case=case,n=p.n,k=row['width'],score=str(val),ref=str(ref),delta=str(val-ref),status=status,wall=dt)
  data.update({x:meta.get(x,'')for x in ['prep','sec','upper','rss','states','edges']})
  result.append(data);print(case,status,val-ref,dt,flush=True)
  with open(D/(name+'.csv'),'w')as f:
   wr=csv.DictWriter(f,result[0]);wr.writeheader();wr.writerows(result)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3]if len(sys.argv)>3 else '2',sys.argv[4]if len(sys.argv)>4 else '1024',len(sys.argv)>5)
