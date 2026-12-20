from zipcheck import *
from itertools import permutations
def run(exe='twin'):
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(126):
   typ=(h//7)%3;n=2+h%7
   data,perm,scalar,ok=make(75890+h,n,typ)
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/exe,'0.8',str(h),td/'w','1'],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);found=(int(z['first_gain']) if z['k']>1 else 0)+scalar(perm)
   team=list(map(int,z['side']))
   lhs=[[x for x in perm if team[x]==i]for i in range(2)]
   def insidepath(v):
    done=[set(),set()];wrong=[0,0]
    for x in v:
     i=team[x];done[i].add(x);wrong[i]=len(done[i]-set(lhs[i][:len(done[i])]))
     if sum(wrong)>1:return False
    return True
   best=scalar(perm);tot=valid=inside=0
   for v in permutations(perm):
    tot+=1
    if ok(v):
     valid+=1
     if insidepath(v):best=max(best,scalar(v));inside+=1
   assert best==found,(h,z,best,found)
   (td/'o').write_bytes(r.stdout);pr=read_problem(td/'p')
   sc,c,_,_=check(pr,td/'o')
   seq=[int(x)-1 for x in r.stdout.split()]
   assert insidepath(seq)
   out.append(dict(seed=h+75890,type=typ,n=n,k=z['k'],tot=tot,valid=valid,inside=inside,best=best,found=found,improved=z['wins']))
 with (P/(exe+'check.csv')).open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out)for k in ('tot','valid','inside','improved')})
if __name__=='__main__':run(*sys.argv[1:])
