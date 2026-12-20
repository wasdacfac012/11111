from zipcheck import *
from itertools import permutations
def admissible(v,rank):
 n=len(v)
 return all(sum(rank[j]<t<=rank[i] for i,j in zip(v,v[1:]))<=1 for t in range(1,n))
def run():
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(126):
   typ=(h//7)%3;n=2+h%7
   seed=69400+h
   if typ==0:seed*=2
   data,perm,scalar,ok=make(seed,n,typ)
   best=scalar(perm);tot=valid=inside=0;ranks={x:i for i,x in enumerate(perm)}
   for v in permutations(perm):
    tot+=1
    if ok(v):
     valid+=1
     if admissible(v,ranks):
      best=max(best,scalar(v));inside+=1
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/'seam','0.8','0',td/'w'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);found=int(z['first_gain'])+scalar(perm)
   assert z['complete']==1 and found<=best
   if typ==0:assert found==best,(h,z,best,found)
   (td/'o').write_bytes(r.stdout);pr=read_problem(td/'p')
   sc,c,_,_=check(pr,td/'o')
   seq=[int(x)-1 for x in r.stdout.split()]
   assert admissible(seq,ranks)
   out.append(dict(seed=seed,type=typ,n=n,tot=tot,valid=valid,inside=inside,best=best,found=found,matched=int(best==found),improved=z['wins']))
 with (P/'seamcheck.csv').open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 for typ in range(3):
  sub=[x for x in out if x['type']==typ]
  print(typ,len(sub),{k:sum(x[k]for x in sub)for k in ('tot','valid','inside','matched','improved')})
if __name__=='__main__':run()
