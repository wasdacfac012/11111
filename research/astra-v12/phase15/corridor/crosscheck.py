from zipcheck import *
from itertools import permutations
def run(exe='cross'):
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(126):
   typ=(h//7)%3;n=2+h%7;d=1+(h//3)%3
   data,perm,scalar,ok=make(56800+h,n,typ)
   best=scalar(perm);tot=valid=inside=0
   for v in permutations(perm):
    tot+=1
    if ok(v):
     valid+=1
     if all(len(set(v[:j])-set(perm[:j]))<=d for j in range(1,n)):
      best=max(best,scalar(v));inside+=1
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/exe,'0.8','0',td/'w',str(d),'once'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);found=int(z['first_gain'])+scalar(perm)
   assert best==found,(h,z,best,found)
   (td/'o').write_bytes(r.stdout);pr=read_problem(td/'p')
   sc,c,_,_=check(pr,td/'o')
   seq=[int(x)-1 for x in r.stdout.split()]
   assert all(len(set(seq[:j])-set(perm[:j]))<=d for j in range(1,n))
   out.append(dict(seed=h+56800,type=typ,n=n,d=d,k=z['k'],tot=tot,valid=valid,inside=inside,best=best,found=found,improved=z['wins']))
 with (P/(exe+'check.csv')).open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out)for k in ('tot','valid','inside','improved')})
if __name__=='__main__':run(*sys.argv[1:])
