from zipcheck import *
from itertools import permutations
def run(exe='nest'):
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(126):
   typ=(h//7)%3;n=2+h%7;size=1+h//7%4
   data,perm,scalar,ok=make(31000+h,n,typ)
   def included(v):
    def parse(l,r):
     if l>=r:return True
     if v[l]==perm[l]:return parse(l+1,r)
     for m in range(1,min(size,(r-l)//2)+1):
      for t in range(l+2*m,r+1):
       if tuple(v[l:l+m])==tuple(perm[t-m:t])and tuple(v[t-m:t])==tuple(perm[l:l+m])and parse(l+m,t-m)and parse(t,r):return True
     return False
    return parse(0,n)
   best=scalar(perm);tot=valid=inside=0
   for v in permutations(perm):
    tot+=1
    if ok(v):
     valid+=1
     if included(v):best=max(best,scalar(v));inside+=1
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/exe,'0.8','0',td/'w','0',str(size),'once'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);found=int(z['first_gain'])+scalar(perm)
   assert best==found,(h,z,best,found)
   (td/'o').write_bytes(r.stdout);pr=read_problem(td/'p');sc,c,_,_=check(pr,td/'o')
   seq=[int(x)-1 for x in r.stdout.split()];assert included(seq)
   out.append(dict(seed=h+31000,type=typ,n=n,maxsize=size,tot=tot,valid=valid,inside=inside,best=best,found=found,improved=z['wins'],nesting=z['nesting']))
 with (P/(exe+'check.csv')).open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out)for k in ('tot','valid','inside','improved')})
if __name__=='__main__':run(*sys.argv[1:])
