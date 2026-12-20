from zipcheck import *
from itertools import permutations
def run(exe='diverge'):
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(126):
   typ=(h//7)%3;n=2+h%7
   data,perm,scalar,ok=make(42000+h,n,typ)
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/exe,'1',str(h),td/'w','100','0'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);pr=read_problem(td/'p');(td/'o').write_bytes(r.stdout)
   b,c,_,_=check(pr,td/'w');v,c,_,_=check(pr,td/'o')
   n,L,B,q,o,pin,pout,g,r,ed,win=pr
   tot=valid=0;best=-1e80
   for u in permutations(perm):
    tot+=1
    if not ok(u):continue
    cost=0;toks=L;G=R=0
    for i,x in enumerate(u):
     cost+=toks*pin[x]+o[x]*pout[x];toks+=o[x]
     if i:G+=g[u[i-1]][x];R+=r[u[i-1]][x]
    if cost>B:continue
    valid+=1
    val=Decimal(100)*(sum(q)+G)/(sum(q)+100000*(n-1))*(-Decimal(cost)/B-Decimal(R)/500000).exp()
    best=max(best,val)
   assert v>=b and best<=Decimal(str(z['rootUB']))
   out.append(dict(seed=h+42000,type=typ,n=n,k=z['k'],tot=tot,valid=valid,best=best,found=v,hit=int(abs(best-v)<Decimal('1e-12')),improved=z['wins'],events=z['events'],terminals=z['terminals']))
 with (P/(exe+'check.csv')).open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out)for k in ('tot','valid','improved','hit','events','terminals')})
if __name__=='__main__':run(*sys.argv[1:])
