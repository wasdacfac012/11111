from zipcheck import *
from itertools import permutations,combinations
from decimal import localcontext
T=10**10;RNG=10**8
def one(z,pr,lines,perm):
 n,L,B,q,o,pin,pout,g,r,ed,win=pr
 k=z['width'];H=z['H']
 Y=iter(lines)
 nk,nn,hh,pair,tri=next(Y)
 assert (k,n,H)==(nk,nn,hh)
 rows=[next(Y) for i in range(n)]
 chains=[[]for j in range(k)]
 for i,(a,b,p,qq)in sorted(enumerate(rows),key=lambda a:a[1][1]):
  assert len(chains[a])==b
  chains[a].append(i)
 pairs={}
 for a,b in combinations(range(k),2):
  aa,bb,value=next(Y);assert (aa,bb)==(a,b);pairs[a,b]=value
 reported={}
 for a,b,c,d,u,v in Y:reported[a,b,c]=(d,u,v)
 lo=[a for a,b in win];hi=[b for a,b in win]
 pred=[set()for i in range(n)];succ=[set()for i in range(n)]
 for a,b in ed:pred[b].add(a);succ[a].add(b)
 for x in perm:
  for v in tuple(pred[x]):pred[x]|=pred[v];lo[x]=max(lo[x],1+lo[v])
  lo[x]=max(lo[x],len(pred[x]))
 for x in perm[::-1]:
  for v in tuple(succ[x]):succ[x]|=succ[v];hi[x]=min(hi[x],hi[v]-1)
  hi[x]=min(hi[x],n-1-len(succ[x]))
 def charge(cost):return min(B,cost)*T//B
 def reduced(x,y):
  if x==y or y in pred[x] or (succ[x]&pred[y]) or max(lo[x]+1,lo[y])>min(hi[x]+1,hi[y]):return 0
  return max(0,(T*g[x][y]+H-1)//H-T//500000*r[x][y]-rows[x][2]-rows[y][3])
 def value(S):
  jobs=sum((chains[a]for a in S),[]);outside=n-len(jobs)
  def rec(placed,last,score,done,tokens):
   if placed==len(jobs):return score
   best=-10**40
   for a in S:
    if done[a]==len(chains[a]):continue
    x=chains[a][done[a]]
    if not (lo[x]<=placed+outside and placed<=hi[x]):continue
    if any(any(y in pred[x]or hi[y]<=lo[x]for y in chains[b][done[b]:])for b in S if b!=a):continue
    s=score-sum(charge(tokens[b]*pin[x])for b in S if b!=a)
    if last>=0 and rows[last][0]!=a:s+=reduced(last,x)
    done[a]+=1;tokens[a]+=o[x];best=max(best,rec(placed+1,x,s,done,tokens));tokens[a]-=o[x];done[a]-=1
   return best
  return rec(0,-1,0,[0]*k,[0]*k)
 for p in pairs:assert pairs[p]==value(p),(p,pairs[p],value(p))
 for h in combinations(range(k),3):
  true=sum(pairs[p]for p in combinations(h,2))-value(h)
  assert true==reported.get(h,(0,0,0))[0]
 for i,key in enumerate(['greedy','frac'],1):
  for p in pairs:assert sum(z[i]for h,z in reported.items()if set(p)<=set(h))<=RNG
  assert all(0<=z[i]<=RNG for z in reported.values())
  assert z[key]==sum(y[0]*y[i]for y in reported.values())//RNG
 assert tri==pair-max(z['greedy'],z['frac'])
 return len(pairs),len(list(combinations(range(k),3)))
def run():
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(105):
   typ=(h//7)%3;n=2+h%7
   data,perm,scalar,ok=make(99780+h,n,typ)
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/'tri',td/'w','75','1',td/'diag'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);pr=read_problem(td/'p')
   pairs,triples=one(z,pr,[list(map(int,line.split())) for line in (td/'diag').read_text().splitlines()],perm)
   n,L,B,q,o,pin,pout,g,r,ed,win=pr
   legal=0;tot=0;best=-1e80
   for v in permutations(perm):
    tot+=1
    if not ok(v):continue
    score=0;cost=0;toks=L;G=R=0
    for i,x in enumerate(v):
     cost+=toks*pin[x]+o[x]*pout[x];toks+=o[x]
     if i:G+=g[v[i-1]][x];R+=r[v[i-1]][x]
    if cost>B:continue
    assert scalar(v)*T<=z['targetTriple']*z['H']*500000*B
    legal+=1
    with localcontext()as ctx:
     ctx.prec=65
     exact=Decimal(100)*(sum(q)+G)/(sum(q)+100000*(n-1))*(-Decimal(cost)/B-Decimal(R)/500000).exp()
     assert exact<=Decimal(str(z['triple_upper']))
     best=max(best,exact)
   out.append(dict(seed=h+99780,type=typ,tot=tot,legal=legal,best=best,pairs=pairs,triplesChecked=triples,improved=int(z['targetPair']>z['targetTriple']),**z))
 with (P/'tricheck.csv').open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out) for k in ('tot','legal','pairs','triplesChecked','improved')})
if __name__=='__main__':run()
