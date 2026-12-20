from zipcheck import *
from itertools import permutations
def run():
 out=[]
 with tempfile.TemporaryDirectory()as td:
  td=Path(td)
  for h in range(105):
   typ=(h//7)%3;n=2+h%7
   data,perm,scalar,ok=make(61100+h,n,typ)
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   pr=read_problem(td/'p');n,L,B,Q,O,F,Pout,G,R,E,W=pr
   rng=random.Random(h+7331)
   def val(v):
    s=L;c=g=r=0
    for t,i in enumerate(v):
     c+=s*F[i]+O[i]*Pout[i];s+=O[i]
     if t:g+=G[v[t-1]][i];r+=R[v[t-1]][i]
    return g,r,c
   paths=[v for v in permutations(perm)if ok(v)]
   legal=[v for v in paths if val(v)[2]<=B]
   second=rng.choice([v for v in legal if list(v)!=perm] or legal)
   (td/'b').write_text(' '.join(str(i+1)for i in second))
   x=check(pr,td/'w');y=check(pr,td/'b')
   H=sum(Q)+(x if x[0]>=y[0]else y)[2]
   def error(v):
    g,r,c=val(v)
    return (500000*g-H*r)*B-H*500000*c
   def good(v):
    return all(min(perm.index(i),second.index(i))<=j<=max(perm.index(i),second.index(i)) for j,i in enumerate(v))
   inner=[v for v in paths if good(v)]
   gain=max(map(error,inner))-max(error(perm),error(second))
   z=subprocess.run([P/'mesh','0.8',td/'w',td/'b','65536','0'],input=data,capture_output=True,check=True)
   diag=json.loads(z.stderr);assert diag['complete']==1
   assert int(diag['first_gain'])==gain,(h,diag,gain)
   (td/'o').write_bytes(z.stdout);check(pr,td/'o')
   out.append(dict(seed=61100+h,type=typ,n=n,k=diag['k'],tot=len(paths),valid=len(legal),inside=len(inner),best=gain,found=diag['first_gain'],improved=(diag['wins']>0)))
 with (P/'meshcheck.csv').open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 print(len(out),{k:sum(x[k]for x in out)for k in ('tot','valid','inside','improved')})
if __name__=='__main__':run()
