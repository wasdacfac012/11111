#!/usr/bin/env python3
"""Independent all-permutations test of rounded scalar DP, trace, and bound.
No oracle routes supplied to candidate."""
from pathlib import Path
import sys,random,itertools,subprocess,json,csv,math
from decimal import Decimal,getcontext
getcontext().prec=60
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'phase12'))
from small_exact import Problem, encode, read_problem
BIN=ROOT/'phase14/bin/rolling'
D=ROOT/'phase14/rolling_small'
D.mkdir(exist_ok=True)
T=10**10; M=10**6
def make(seed):
 r=random.Random(778267+seed)
 n=4+seed%6;k=2+seed%3;k=min(k,n)
 witness=r.sample(range(n),n);pos={j:i for i,j in enumerate(witness)}
 ch=[[]for a in range(k)]
 for a,j in enumerate(witness[:k]):ch[a].append(j)
 for j in witness[k:]:ch[r.randrange(k)].append(j)
 ed={(a,b)for c in ch for a,b in zip(c,c[1:])}
 # preserve incomparable chain heads
 heads={c[0]for c in ch}
 for a,b in itertools.combinations(witness,2):
  if b not in heads and r.random()<[0,.12,.45][seed%3]:ed.add((a,b))
 win=[]
 for j in range(n):
  t=pos[j];win.append((0,n-1) if seed%4==0 else (r.randrange(t+1),r.randrange(t,n)))
 init=r.randrange(1,200001);q=[r.randrange(100001)for _ in range(n)]
 pin=[r.randrange(1,10001)for _ in range(n)]
 out=[r.randrange(50001)for _ in range(n)]
 if seed%9==0:out=[4*x for x in pin]
 if seed%11==0:out=[r.choice([0,0,1,50000])for _ in range(n)]
 pout=[r.randrange(1,10001)for _ in range(n)]
 gain=[[r.randrange(100001)for _ in range(n)]for _ in range(n)]
 risk=[[(v//100 if seed%5==0 else r.randrange(1001))for v in row]for row in gain]
 fixed=init*sum(pin)+sum(a*b for a,b in zip(out,pout))
 wg=fixed+sum(out[a]*pin[b]for t,a in enumerate(witness)for b in witness[t+1:])
 b=wg+[0,r.randrange(1,10**8),10**12][seed%3]
 return Problem(n,init,b,q,out,pin,pout,gain,risk,sorted(ed),win)
def examine(p):
 allv=[];fixed=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
 for path in itertools.permutations(range(p.n)):
  pos={j:i for i,j in enumerate(path)}
  if any(pos[a]>=pos[b]for a,b in p.edges) or any(not p.win[j][0]<=pos[j]<=p.win[j][1]for j in path):continue
  o=0;c=[]
  for j in path:c.append(o*p.pin[j]);o+=p.out[j]
  bill=fixed+sum(c);g=[p.gain[a][b]for a,b in zip(path,path[1:])];r=sum(p.risk[a][b]for a,b in zip(path,path[1:]))
  X=sum(p.quality)+sum(g)
  score=Decimal(100)*X/Decimal(sum(p.quality)+100000*(p.n-1))*(-Decimal(bill)/p.budget-Decimal(r)/500000).exp()
  allv.append((path,c,g,bill,r,score))
 return allv
def run(path,trace,H,mu):
 z=subprocess.run([str(BIN),'.7','-',str(trace),str(H),str(mu)],input=path.read_bytes(),capture_output=True,timeout=2)
 if z.returncode!=0:raise RuntimeError((path,z.returncode,z.stderr.decode()))
 return tuple(int(i)-1 for i in z.stdout.split()),json.loads(z.stderr)
def main():
 rows=[];full=0;recovered=0;nv=0;nb=0
 for seed in range(96):
  p=make(seed);path=D/f'N{seed:03}.in';path.write_bytes(encode(p))
  v=examine(p);fed=[a for a in v if a[3]<=p.budget];assert fed
  opt=max(a[5]for a in fed);nv+=len(v);nb+=len(fed)
  H=max(1,sum(p.quality)+seed%7*10000);normal=sum(p.quality)+100000*(p.n-1);H=min(H,normal)
  for mu in (0,M,14*M,400*M):
   coeff=((T//M)*mu*(1<<48))//p.budget
   def obj(a):return sum((T*x+H-1)//H for x in a[2])-T//500000*a[4]-sum(min(1<<52,coeff*c>>48)for c in a[1])
   best=max(map(obj,v));feasible_bill={a[3]for a in v if obj(a)==best}
   out,d=run(path,48000000,H,mu)
   assert d['geometry'] and not d['time_cap'] and d['scalar_value']==best,(seed,mu,best,d)
   assert d['scalar_route_bill']in feasible_bill,(seed,mu,feasible_bill,d)
   actual={a[0]:a[5]for a in fed}
   assert out in actual and abs(Decimal(str(d['score']))-actual[out])<Decimal('1e-12')
   assert Decimal(str(d['score_upper']))+Decimal('1e-12')>=opt,(seed,mu,opt,d)
   full+=1
   trace=max(2,math.ceil(d['cells']/(p.n+1)*2))
   # Need choose cap >= largest layer; retry no geometry (not a failure).
   for trial in range(4):
    out2,d2=run(path,trace,H,mu)
    if d2['geometry']:break
    trace*=2
   assert d2['geometry'] and d2['scalar_value']==best and d2['scalar_route_bill']==d['scalar_route_bill'] and out2==out
   assert Decimal(str(d2['score_upper']))+Decimal('1e-12')>=opt
   recovered+=int(d2['recovers']>0)
   rows.append({'case':path.stem,'n':p.n,'chains':d['chains'],'mu':mu,'H':H,'geom':len(v),'valid':len(fed),'scalar_opt':best,'scalar_bill':d['scalar_route_bill'],'actual':str(actual[out]),'optimal':str(opt),'upper':d['score_upper'],'checkpoint_recovers':d2['recovers'],'checkpoint_cap':trace})
  if (seed+1)%12==0:print(seed+1,full,recovered,nv,nb,flush=True)
 with (D/'results.csv').open('w') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 print('PASS',96,'full',full,'checkpoint',full,'checkpoint_active',recovered,'geometry-valid permutations',nv,'budget-valid permutations',nb)
if __name__=='__main__':main()
