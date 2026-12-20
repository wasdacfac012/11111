"""Independent AP forced assignments / factor enumeration / real nonlinear exhaustive verifier."""
import csv,sys,os,json,itertools,math,decimal,subprocess,tempfile,resource,pathlib
from pathlib import Path
from decimal import Decimal
decimal.getcontext().prec=70
ROOT=Path(__file__).resolve().parents[2]; D=ROOT/'phase15/arc';sys.path.insert(0,str(ROOT/'phase12'))
from small_exact import mk, encode
from benchmark import read_problem,score_order
T=10**10
def run(p,w,ex,mu,tmp):
 n=p.n
 wf=tmp/'wit';wf.write_text(' '.join(str(i+1)for i in w))
 prefix=tmp/'arcs'
 r=subprocess.run([ex,str(wf),str(mu),'8','3',str(prefix),'0'],input=encode(p),capture_output=True,check=True,timeout=4.3)
 stats=json.loads(r.stdout,parse_float=Decimal)
 with open(str(prefix)+'.flow')as f:
  m,k,H,mu,paybase,ap,sumfac=map(int,f.readline().split());assert m==n
  cs=[list(map(int,f.readline().split()))[1:]for _ in range(k)]
  assert sorted(sum(cs,[]))==list(range(n));win=[];Px={};Qx={};INF=1<<58
  for i in range(n+1):
   win.append(list(map(int,f.readline().split())))
   for b,bset in enumerate(cs):
    z=list(map(int,f.readline().split()));r=len(bset)+1
    assert len(z)==2*r
    Px[i,b]=z[:r];Qx[i,b]=z[r:]
 
  pre=[[False]*n for i in range(n)]
  for i,j in p.edges:pre[i][j]=True
  for z in range(n):
   for i in range(n):
    for j in range(n):pre[i][j]|=pre[i][z] and pre[z][j]
  def expense(b):return T*mu*min(b,p.budget)//(p.budget*1024)
  fixed=p.initial*sum(p.pin)+sum(t*f for t,f in zip(p.out,p.pout))
  assert -paybase==expense(fixed+sum(p.out[i]*p.pin[j]for s in cs for t,i in enumerate(s)for j in s[t+1:]))-T*(mu-1024)//1024
  total=0;price=[[0]*(n+1)for i in range(n+1)]
  for i,j in itertools.product(range(n+1),repeat=2):
   price[i][j]=sum(min(x+y for x,y in zip(Px[i,b],Qx[j,b])) for b in range(k))
  for ai,bi in itertools.combinations(range(k),2):
   U,V=cs[ai],cs[bi];size=len(U)+len(V)
   best=None
   for mask in itertools.combinations(range(size),len(U)):
    a=iter(U);b=iter(V);seq=[next(a)if r in mask else next(b) for r in range(size)]
    if any(not (win[i][0]<=r+n-size and r<=win[i][1]) for r,i in enumerate(seq)):continue
    if any(pre[j][i]or win[j][1]<=win[i][0] for r,i in enumerate(seq)for j in seq[r+1:] if (i in U)!=(j in U)):continue
    cost=sum(expense(sum(p.out[j]for j in seq[:r]if (i in U)!=(j in U))*p.pin[i])for r,i in enumerate(seq))
    z=-cost
    for r,i in enumerate(seq):
      b=bi if i in U else ai;t=len(set(seq[:r])&set(cs[b]))
      assert Px[i,b][t]<INF and Qx[i,b][t]<INF
      z+=Px[i,b][t]+Qx[i,b][t]
    if best is None or z>best:best=z
   assert best is not None
   total+=best
  assert total+paybase==sumfac
 lane={i:(a,r)for a,s in enumerate(cs)for r,i in enumerate(s)}
 weights={}
 for i in range(n):
  if win[i][0]==0 and price[n][i]<INF//2:weights[n,i]=-price[n][i]
  if win[i][1]==n-1 and price[i][n]<INF//2:weights[i,n]=-price[i][n]
  for j in range(n):
   if price[i][j]>=INF//2 or i==j or pre[j][i] or any(pre[i][h] and pre[h][j]for h in range(n))or max(win[i][0]+1,win[j][0])>min(win[i][1]+1,win[j][1]):continue
   if lane[i][0]==lane[j][0]and lane[i][1]+1!=lane[j][1]:continue
   weights[i,j]=(T*p.gain[i][j]+H-1)//H-T//500000*p.risk[i][j]-price[i][j]
 # Independent subset maxima, enumerate by row, force arc at each step by prefix/suffix merge.
 preap=[{0:0}]
 for i in range(n+1):
  nxt={}
  for mask,prev in preap[i].items():
   for j in range(n+1):
    if not mask>>j&1 and (i,j) in weights:
     m=mask|1<<j;nxt[m]=max(nxt.get(m,-10**25),prev+weights[i,j])
  preap.append(nxt)
 assert ap==max(preap[-1].values())
 sa=preap[-1].copy();sa={m:0 for m in sa};loss={}
 for i in range(n,-1,-1):
  nx={}
  for mask,prev in preap[i].items():
   for j in range(n+1):
    m=mask|1<<j
    if m!=mask and m in sa and (i,j) in weights:
     mx=sa[m]+weights[i,j];nx[mask]=max(nx.get(mask,-10**25),mx);loss[i,j]=min(loss.get((i,j),10**25),ap-prev-mx)
  sa=nx
 assert sa[0]==ap and ap+total+paybase==stats['dual']<=stats['base']
 out={(int(row['from'])-1,int(row['to'])-1):int(row['loss'])for row in csv.DictReader(open(str(prefix)+'.csv'))}
 assert loss==out
 # Verify every feasible path and every forced arc against tangent values exactly.
 count=0;best=Decimal(-1);maxn=None
 def walk(mask,seq,c,g,r,o):
  nonlocal count,best,maxn
  if c>p.budget:return
  if len(seq)==n:
   count+=1;N=T*g*p.budget-(T//500000)*r*p.budget*H-T*c*H
   maxn=N if maxn is None else max(maxn,N)
   for i,j in zip([n]+seq,seq+[n]):
    assert N<=(stats['dual']-out[i,j])*p.budget*H
   s=Decimal(100)*(sum(p.quality)+g)/(sum(p.quality)+100000*(n-1))*(-Decimal(c)/p.budget-Decimal(r)/500000).exp()
   best=max(best,s);return
  for j in range(n):
   if mask>>j&1 or not p.win[j][0]<=len(seq)<=p.win[j][1] or any(b==j and not mask>>a&1 for a,b in p.edges):continue
   walk(mask|1<<j,seq+[j],c+o*p.pin[j],g+(p.gain[seq[-1]][j]if seq else 0),r+(p.risk[seq[-1]][j]if seq else 0),o+p.out[j])
 walk(0,[],fixed,0,0,0)
 assert count and stats['ub']>=best
 return dict(n=n,k=k,mu=mu,legal=count,aploss=len(loss),factors=k*(k-1)//2,true=best,ub=stats['ub'],base=stats['base_ub'],maxN=maxn)
def check(ex):
 with tempfile.TemporaryDirectory()as td:
  rows=[]
  for i in range(126):
   p,w=mk(i+467296);mu=(1024,1536,4096)[i%3]
   rows.append(dict(seed=i+467296,**run(p,w,ex,mu,Path(td))))
  with open(D/'flow_small.csv','w')as f:
   wr=csv.DictWriter(f,rows[0]);wr.writeheader();wr.writerows(rows)
  print('PASS',len(rows),{x:sum(t[x]for t in rows)for x in ['legal','aploss','factors']})
def dev(ex):
 inp=ROOT/'phase12/dev/inputs'; hist=ROOT/'upload15/Primal/formal_historical_S03_macro'
 files=[(p,ROOT/'phase12/dev_baseline/r1'/(p.stem+'.baseline.out'))for p in sorted(inp.glob('*.in'))]
 files += [(p,hist/('R1_'+p.stem+'_control.out'))for p in sorted((ROOT/'phase15/s03').glob('*.in'))]
 rows=[]
 for fp,wit in files:
  with tempfile.TemporaryDirectory()as td:
   out=Path(td)/'arc'
   r=subprocess.run([ex,str(wit),'1024','4','1.9',str(out),'24'],stdin=open(fp),capture_output=True,timeout=4.3,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20)))
   if r.returncode:print('skip',fp.stem,r.returncode,r.stderr[:240]);continue
   stats=json.loads(r.stdout,parse_float=Decimal)
   w=list(map(int,wit.read_text().split()));arcs=list(zip([len(w)+1]+w,w+[len(w)+1]))
   hits=[0,0,0,0];matched=0;count={}
   for row in csv.DictReader(open(str(out)+'.csv')):
    i,j=map(int,(row['from'],row['to']));count[i]=count.get(i,0)+1
    if (i,j) in arcs:
      for x,b in enumerate([1,4,8,24]):hits[x]+=count[i]<=b
      matched+=int(row['chosen'])
   score=score_order(read_problem(fp),[i-1 for i in w],exact=True)['score']
   rows.append(dict(case=fp.stem,score=score,**stats,matched=matched,h1=hits[0],h4=hits[1],h8=hits[2],h24=hits[3]))
   print(fp.stem,stats['base_ub'],stats['ub'],matched,hits,flush=True)
 with open(D/'flow_dev.csv','w')as f:
  wr=csv.DictWriter(f,rows[0]);wr.writeheader();wr.writerows(rows)
if __name__=='__main__':
 os.sched_setaffinity(0,{2});ex=sys.argv[1];check(ex) if len(sys.argv)==2 else dev(ex)
