import os,csv,random,sys,subprocess,time,tempfile,resource,math,json
from itertools import permutations
from pathlib import Path
D=Path(__file__).resolve().parent;root=D.parents[2]
sys.path.insert(0,str(root/'phase12'))
sys.path.insert(0,str(D.parent/'carry'))
from benchmark import read_problem,score_order
from small_exact import mk,encode
from probe import samples,get
os.sched_setaffinity(0,{2})
def save(name,rows):
 with (D/(name+'.csv')).open('w')as f:
  w=csv.DictWriter(f,list(dict.fromkeys(x for row in rows for x in row)))
  w.writeheader();w.writerows(rows)
def call(exe,cap,p,parents,text,geometry=None):
 env=dict(os.environ)
 if geometry is not None:env['GEOM']=str(geometry)
 t=time.perf_counter()
 r=subprocess.run([exe,'3.85',str(cap),*parents],env=env,timeout=4.3,input=text,capture_output=True,check=True,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20)))
 wall=time.perf_counter()-t
 st=json.loads(r.stderr.splitlines()[-1]);P=[int(a)-1 for a in r.stdout.split()]
 assert sorted(P)==list(range(p.n))
 assert all(a<=P.index(i)<=b for i,(a,b)in enumerate(p.win))and all(P.index(i)<P.index(j)for i,j in p.edges)
 v=score_order(p,P,exact=True);assert v['cost']<=p.budget and abs(st['score']-float(v['score']))<1e-10
 ref=max(score_order(p,get(q),exact=True)['score']for q in parents)
 assert abs(st['ref']-float(ref))<1e-10
 st.update(score=str(v['score']),ref=str(ref),gain=str(v['score']-ref),wall=wall,cap=cap,status='ok')
 return st,r.stdout
def masks(P):
 x=0;seq=[x]
 for t in P:x|=1<<t;seq.append(x)
 return seq
def check(exe):
 rows=[]
 with tempfile.TemporaryDirectory() as tmp:
  files=[Path(tmp)/str(i)for i in range(3)];g=Path(tmp)/'geo'
  for seed in range(712000,712112):
   p,w=mk(seed);rd=random.Random(seed)
   fees=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
   legal=[];allp=[]
   for P in permutations(range(p.n)):
    if any(not a<=P.index(i)<=b for i,(a,b) in enumerate(p.win)) or any(P.index(i)>=P.index(j) for i,j in p.edges):continue
    c=sum(p.out[a]*p.pin[b] for t,a in enumerate(P)for b in P[t+1:])
    ga=sum(p.gain[a][b]for a,b in zip(P,P[1:]));ri=sum(p.risk[a][b]for a,b in zip(P,P[1:]))
    if c+fees<=p.budget:legal.append(P)
    allp.append((P,masks(P),c,ga,ri))
   ps=[tuple(w),rd.choice(legal),rd.choice(legal)]
   for file,P in zip(files,ps):file.write_text(' '.join(str(x+1)for x in P))
   best=max(ps,key=lambda P:score_order(p,P,exact=True)['score'])
   H=sum(p.quality)+sum(p.gain[a][b] for a,b in zip(best,best[1:]))
   pref=[masks(P)for P in ps];keys=list(dict.fromkeys(x for q in pref for x in q))
   for cap in [4,64]:
    st,_=call(exe,cap,p,files,encode(p),g)
    links={x:set()for x in keys}
    for q in pref:
     for x,y in zip(q,q[1:]):links[x].add(y)
    for line in g.read_text().splitlines():
     u,i,j,end,v,vol,dst=map(int,line.split())
     assert vol<=cap and keys[v]==pref[dst][end]and keys[u]&keys[v]==keys[u]
     links[keys[u]].update(pref[dst][j:end+1])
    values=[];reference=None
    for P,pre,c,ga,ri in allp:
     reached={0}
     for x in pre:
      if x in reached and x in links:reached.update(links[x])
     if pre[-1]not in reached:continue
     W=(500000*ga-H*ri)*p.budget-H*500000*c
     if P==best:reference=W
     values.append(W)
    assert st['maximum']==max(values) and st['reference']==reference,(seed,st,max(values),reference)
    rows.append(dict(seed=seed,perms=math.factorial(p.n),proto=len(allp),accepted=len(values),**st))
 save('small',rows);print('PASS',len(rows),sum(t['perms']for t in rows),sum(t['accepted']for t in rows),flush=True)
def dev(exe):
 rows=[];dest=D/'dev';dest.mkdir(exist_ok=True)
 for r in csv.DictReader(open(D.parent/'cold.csv')):
  c=r['case'];inp,anch,alt=samples(c)
  ps=[anch,*[alt[s] for s in (['old1','old2']if c.startswith('S03')else ['cold','arrival'])]]
  p=read_problem(inp)
  try:
   st,out=call(exe,4096,p,ps,inp.read_bytes());(dest/(c+'.out')).write_bytes(out)
  except Exception as exc:
   st={'status':repr(exc),'score':0}
  print(c,st.get('gain'),st.get('wall'),st['status'],flush=True)
  rows.append(dict(case=c,**st));save('dev',rows)
if __name__=='__main__':
 if 'dev'not in sys.argv:check(sys.argv[1])
 if 'small'not in sys.argv:dev(sys.argv[1])
